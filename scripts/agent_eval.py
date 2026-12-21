#!/usr/bin/env python3
"""Tier 1 North Star agent evaluation harness for CrucibleFEA."""

import argparse
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

REPO = Path(__file__).resolve().parents[1]


def find_crucible(explicit: str) -> str:
    if explicit:
        return explicit
    return str(REPO / "build" / "crucible")


def find_anvil(explicit: str) -> str:
    if explicit and Path(explicit).is_file():
        return explicit
    env = os.environ.get("ANVIL_BIN", "").strip()
    if env and Path(env).is_file():
        return env
    found = shutil.which("anvil")
    if found:
        return found
    sibling = REPO.parent / "anvil-mesh" / "target" / "release" / "anvil"
    try:
        if sibling.is_file():
            return str(sibling)
    except OSError:
        pass
    return ""


def run_cmd(cmd, cwd=REPO):
    t0 = time.monotonic()
    p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    dt_ms = round((time.monotonic() - t0) * 1000.0, 2)
    return {
        "cmd": cmd,
        "rc": p.returncode,
        "stdout": p.stdout,
        "stdout_bytes": len(p.stdout.encode("utf-8")),
        "stderr_bytes": len(p.stderr.encode("utf-8")),
        "elapsed_ms": dt_ms,
    }


def make_quad_mesh_json(nx: int, ny: int, lx: float, ly: float, y_offset: float = 0.0):
    nodes = []
    for j in range(ny + 1):
        for i in range(nx + 1):
            nodes.append({
                "x": lx * i / nx,
                "y": ly * j / ny + y_offset,
                "z": 0.0,
            })
    quads = []
    for j in range(ny):
        for i in range(nx):
            n0 = j * (nx + 1) + i
            n1 = n0 + 1
            n2 = n1 + (nx + 1)
            n3 = n0 + (nx + 1)
            quads.append([n0, n1, n2, n3])
    return {"dim": 2, "nodes": nodes, "quad_elements": quads}


def task_t1_bracket_step(exe: str, anvil: str, tmp: Path) -> dict:
    step = REPO.parent / "anvil-mesh" / "examples" / "bracket_fea.step"
    spec = REPO.parent / "anvil-mesh" / "examples" / "bracket_fea_mesh_spec.json"
    try:
        has_inputs = bool(anvil) and step.is_file() and spec.is_file()
    except OSError:
        has_inputs = False
    if not has_inputs:
        return {
            "id": "T1_bracket_step_to_verified",
            "passed": True,
            "skipped": True,
            "reason": "anvil binary or bracket_fea.step not available in this environment",
            "calls": 0,
            "stdout_bytes": 0,
            "elapsed_ms": 0.0,
        }

    mesh_out = tmp / "t1_mesh"
    p1 = run_cmd([anvil, "plan", str(spec), "--out", str(mesh_out)])
    assert p1["rc"] == 0, p1["stdout"]
    ahash = json.loads(p1["stdout"])["plan_hash"]
    p2 = run_cmd([anvil, "mesh", "generate", str(spec), "--out", str(mesh_out), "--approve", ahash])
    assert p2["rc"] == 0, p2["stdout"]

    starter = mesh_out / "starter_job.json"
    fea_out = tmp / "t1_fea"
    p3 = run_cmd([exe, "plan", str(starter), "--out", str(fea_out)])
    assert p3["rc"] == 0, p3["stdout"]
    fhash = json.loads(p3["stdout"])["plan_hash"]
    p4 = run_cmd([exe, "run", str(starter), "--approve", fhash, "--out", str(fea_out), "--summary"])
    assert p4["rc"] == 0, p4["stdout"]
    res = json.loads(p4["stdout"])
    assert res["verdict"] == "verified", res

    logs = [p1, p2, p3, p4]
    return {
        "id": "T1_bracket_step_to_verified",
        "passed": True,
        "skipped": False,
        "calls": len(logs),
        "stdout_bytes": sum(x["stdout_bytes"] for x in logs),
        "elapsed_ms": round(sum(x["elapsed_ms"] for x in logs), 2),
        "verdict": res["verdict"],
    }


def task_t2_approval_and_reuse(exe: str, tmp: Path) -> dict:
    job = REPO / "examples" / "jobs" / "lug_static.json"
    out_dir = tmp / "t2_lug"
    p1 = run_cmd([exe, "plan", str(job), "--out", str(out_dir)])
    assert p1["rc"] == 0, p1["stdout"]
    pj = json.loads(p1["stdout"])
    ph = pj["plan_hash"]

    p2 = run_cmd([exe, "run", str(job), "--out", str(out_dir), "--summary"])
    assert p2["rc"] == 4, p2["stdout"]
    ev = json.loads(p2["stdout"])
    assert ev["error"]["code"] == "approval_required"
    assert ev["error"]["next"], "expected error.next recovery command"

    p3 = run_cmd([exe, "run", str(job), "--approve", ph, "--out", str(out_dir), "--summary"])
    assert p3["rc"] == 0, p3["stdout"]
    r3 = json.loads(p3["stdout"])
    assert r3["verdict"] == "verified"
    assert r3["reused"] is False

    p4 = run_cmd([exe, "run", str(job), "--approve", ph, "--out", str(out_dir), "--summary"])
    assert p4["rc"] == 0, p4["stdout"]
    r4 = json.loads(p4["stdout"])
    assert r4["reused"] is True

    logs = [p1, p2, p3, p4]
    return {
        "id": "T2_lug_static_approval_and_reuse",
        "passed": True,
        "skipped": False,
        "calls": len(logs),
        "stdout_bytes": sum(x["stdout_bytes"] for x in logs),
        "elapsed_ms": round(sum(x["elapsed_ms"] for x in logs), 2),
        "verdict": r3["verdict"],
    }


def task_t3_thermoelastic(exe: str, tmp: Path) -> dict:
    tdir = tmp / "t3"
    tdir.mkdir(parents=True, exist_ok=True)
    m = make_quad_mesh_json(8, 2, 1.0, 0.2)
    (tdir / "mesh.json").write_text(json.dumps(m))
    x_ends = [i for i, n in enumerate(m["nodes"]) if abs(n["x"]) < 1e-12 or abs(n["x"] - 1.0) < 1e-12]
    y_bot = [i for i, n in enumerate(m["nodes"]) if abs(n["y"]) < 1e-12]
    job = {
        "schema_version": 1,
        "name": "eval_thermo",
        "mesh": "mesh.json",
        "units": "SI",
        "analysis": "thermoelastic",
        "t_ref": 300.0,
        "material": {"E": 200e9, "nu": 0.3, "rho": 7800.0, "thickness": 0.01, "k": 45.0, "alpha": 12e-6},
        "boundary_conditions": [
            {"type": "temperature", "nodes": x_ends, "value": 400.0},
            {"type": "constraint", "nodes": x_ends, "dofs": [0]},
            {"type": "constraint", "nodes": y_bot, "dofs": [1]},
        ],
        "vtk": False,
    }
    jp = tdir / "job.json"
    jp.write_text(json.dumps(job))
    out_dir = tdir / "out"
    p1 = run_cmd([exe, "plan", str(jp), "--out", str(out_dir)])
    assert p1["rc"] == 0, p1["stdout"]
    ph = json.loads(p1["stdout"])["plan_hash"]
    p2 = run_cmd([exe, "run", str(jp), "--approve", ph, "--out", str(out_dir), "--summary"])
    assert p2["rc"] == 0, p2["stdout"]
    r = json.loads(p2["stdout"])
    assert r["verdict"] == "verified"
    assert r["vv_pack"] == "vv-thermoelastic-v1"
    assert abs(r["results"]["max_von_mises_pa"] - 240.0e6) < 2.0e6
    logs = [p1, p2]
    return {
        "id": "T3_thermoelastic_bar",
        "passed": True,
        "skipped": False,
        "calls": len(logs),
        "stdout_bytes": sum(x["stdout_bytes"] for x in logs),
        "elapsed_ms": round(sum(x["elapsed_ms"] for x in logs), 2),
        "verdict": r["verdict"],
    }


def task_t4_buckling(exe: str, tmp: Path) -> dict:
    tdir = tmp / "t4"
    tdir.mkdir(parents=True, exist_ok=True)
    L, H, t = 2.0, 0.1, 0.02
    m = make_quad_mesh_json(20, 4, L, H)
    (tdir / "mesh.json").write_text(json.dumps(m))
    fixed = [i for i, n in enumerate(m["nodes"]) if abs(n["x"]) < 1e-12]
    tip = [i for i, n in enumerate(m["nodes"]) if abs(n["x"] - L) < 1e-12]
    job = {
        "schema_version": 1,
        "name": "eval_buckling",
        "mesh": "mesh.json",
        "units": "SI",
        "analysis": "buckling",
        "integration": "sri",
        "buckling_modes": 2,
        "material": {"E": 200e9, "nu": 0.3, "rho": 7800.0, "thickness": t},
        "boundary_conditions": [
            {"type": "constraint", "nodes": fixed},
            {"type": "force", "nodes": tip, "components": [-200.0, 0.0]},
        ],
        "vtk": False,
    }
    jp = tdir / "job.json"
    jp.write_text(json.dumps(job))
    out_dir = tdir / "out"
    p1 = run_cmd([exe, "plan", str(jp), "--out", str(out_dir)])
    assert p1["rc"] == 0, p1["stdout"]
    ph = json.loads(p1["stdout"])["plan_hash"]
    p2 = run_cmd([exe, "run", str(jp), "--approve", ph, "--out", str(out_dir), "--summary"])
    assert p2["rc"] == 0, p2["stdout"]
    r = json.loads(p2["stdout"])
    assert r["verdict"] == "verified"
    assert r["vv_pack"] == "vv-buckling-v1"
    p_ref = 200.0 * len(tip)
    pcr_fem = r["results"]["critical_load_factor"] * p_ref
    pcr_exact = (math.pi ** 2) * 200e9 * (t * H ** 3 / 12.0) / (4.0 * L ** 2)
    assert abs(pcr_fem - pcr_exact) <= 0.10 * pcr_exact
    logs = [p1, p2]
    return {
        "id": "T4_euler_buckling",
        "passed": True,
        "skipped": False,
        "calls": len(logs),
        "stdout_bytes": sum(x["stdout_bytes"] for x in logs),
        "elapsed_ms": round(sum(x["elapsed_ms"] for x in logs), 2),
        "verdict": r["verdict"],
    }


def task_t5_plasticity(exe: str, tmp: Path) -> dict:
    tdir = tmp / "t5"
    tdir.mkdir(parents=True, exist_ok=True)
    job = {
        "schema_version": 1,
        "name": "eval_plastic",
        "mesh": str(REPO / "examples" / "meshes" / "lug_bracket.msh"),
        "units": "SI",
        "analysis": "plasticity",
        "load_steps": 4,
        "max_nr_iter": 25,
        "nr_tol": 1e-6,
        "material": {"E": 71.7e9, "nu": 0.33, "rho": 2810.0, "thickness": 0.016, "sigma_y": 100.0e6, "hardening_h": 5.0e9},
        "boundary_conditions": [
            {"type": "constraint", "set": "fixed_base"},
            {"type": "force", "set": "pin_bore", "components": [0.0, -500.0, 0.0]},
        ],
        "vtk": False,
    }
    jp = tdir / "job.json"
    jp.write_text(json.dumps(job))
    out_dir = tdir / "out"
    p1 = run_cmd([exe, "plan", str(jp), "--out", str(out_dir)])
    assert p1["rc"] == 0, p1["stdout"]
    ph = json.loads(p1["stdout"])["plan_hash"]
    p2 = run_cmd([exe, "run", str(jp), "--approve", ph, "--out", str(out_dir), "--summary"])
    assert p2["rc"] == 0, p2["stdout"]
    r = json.loads(p2["stdout"])
    assert r["verdict"] == "verified"
    assert r["vv_pack"] == "vv-plasticity-v1"
    assert r["results"]["max_eq_plastic_strain"] > 0.0
    logs = [p1, p2]
    return {
        "id": "T5_t10_plasticity",
        "passed": True,
        "skipped": False,
        "calls": len(logs),
        "stdout_bytes": sum(x["stdout_bytes"] for x in logs),
        "elapsed_ms": round(sum(x["elapsed_ms"] for x in logs), 2),
        "verdict": r["verdict"],
    }


def task_t6_contact(exe: str, tmp: Path) -> dict:
    tdir = tmp / "t6"
    tdir.mkdir(parents=True, exist_ok=True)
    m = make_quad_mesh_json(4, 2, 1.0, 0.5, y_offset=0.001)
    left = [i for i, n in enumerate(m["nodes"]) if abs(n["x"]) < 1e-12]
    top = [i for i, n in enumerate(m["nodes"]) if abs(n["y"] - 0.501) < 1e-12]
    bot = [i for i, n in enumerate(m["nodes"]) if abs(n["y"] - 0.001) < 1e-12]
    m0 = len(m["nodes"])
    m["nodes"].append({"x": -0.5, "y": 0.0, "z": 0.0})
    m1 = len(m["nodes"])
    m["nodes"].append({"x": 1.5, "y": 0.0, "z": 0.0})
    (tdir / "mesh.json").write_text(json.dumps(m))
    job = {
        "schema_version": 1,
        "name": "eval_contact",
        "mesh": "mesh.json",
        "units": "SI",
        "analysis": "contact",
        "contact_penalty": 1e10,
        "contact_max_iter": 20,
        "material": {"E": 200e9, "nu": 0.3, "rho": 7800.0, "thickness": 0.01},
        "boundary_conditions": [
            {"type": "constraint", "nodes": left, "dofs": [0]},
            {"type": "constraint", "nodes": [m0, m1]},
            {"type": "force", "nodes": top, "components": [0.0, -200000.0]},
            {"type": "contact_pair", "nodes": bot, "master_nodes": [m0, m1]},
        ],
        "vtk": False,
    }
    jp = tdir / "job.json"
    jp.write_text(json.dumps(job))
    out_dir = tdir / "out"
    p1 = run_cmd([exe, "plan", str(jp), "--out", str(out_dir)])
    assert p1["rc"] == 0, p1["stdout"]
    ph = json.loads(p1["stdout"])["plan_hash"]
    p2 = run_cmd([exe, "run", str(jp), "--approve", ph, "--out", str(out_dir), "--summary"])
    assert p2["rc"] == 0, p2["stdout"]
    r = json.loads(p2["stdout"])
    assert r["verdict"] == "verified"
    assert r["vv_pack"] == "vv-contact-v1"
    assert r["results"]["active_contact_pairs"] > 0
    assert r["results"]["max_penetration_m"] < 1e-4
    logs = [p1, p2]
    return {
        "id": "T6_q4_contact",
        "passed": True,
        "skipped": False,
        "calls": len(logs),
        "stdout_bytes": sum(x["stdout_bytes"] for x in logs),
        "elapsed_ms": round(sum(x["elapsed_ms"] for x in logs), 2),
        "verdict": r["verdict"],
    }


def run_live(agent: str, exe: str) -> int:
    if not shutil.which(agent):
        print(json.dumps({"status": "error", "message": f"agent CLI '{agent}' not found on PATH"}))
        return 2
    with tempfile.TemporaryDirectory(prefix="crucible_live_eval_") as td:
        work = Path(td)
        shutil.copy2(REPO / "SKILL.md", work / "SKILL.md")
        shutil.copy2(REPO / "examples" / "meshes" / "lug_bracket.msh", work / "lug_bracket.msh")
        prompt = (
            f"Using {exe} and SKILL.md, run a verified linear static analysis on lug_bracket.msh "
            "with fixed_base constrained and [0, -1000, 0] N force on pin_bore. "
            "Write output to ./run_out and stop once verified."
        )
        t0 = time.monotonic()
        if agent == "claude":
            cmd = ["claude", "-p", prompt]
        elif agent == "codex":
            cmd = ["codex", "exec", prompt]
        else:
            cmd = ["opencode", "run", prompt]
        proc = subprocess.run(cmd, cwd=work, capture_output=True, text=True)
        elapsed_s = round(time.monotonic() - t0, 2)
        res_path = work / "run_out" / "result.json"
        verdict = "missing"
        if res_path.is_file():
            verdict = json.loads(res_path.read_text()).get("verdict", "missing")
        report = {
            "mode": "live",
            "agent": agent,
            "agent_rc": proc.returncode,
            "elapsed_s": elapsed_s,
            "verdict": verdict,
            "passed": verdict == "verified",
        }
        print(json.dumps(report, indent=2))
        return 0 if report["passed"] else 1


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["scripted", "live"], default="scripted")
    ap.add_argument("--agent", choices=["claude", "codex", "opencode"], default="claude")
    ap.add_argument("--exe", default="")
    ap.add_argument("--anvil", default="")
    ap.add_argument("--out", default="")
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()

    exe = find_crucible(args.exe)
    if args.mode == "live":
        return run_live(args.agent, exe)

    anvil = find_anvil(args.anvil)
    with tempfile.TemporaryDirectory(prefix="crucible_agent_eval_") as td:
        tmp = Path(td)
        tasks = [
            task_t1_bracket_step(exe, anvil, tmp),
            task_t2_approval_and_reuse(exe, tmp),
            task_t3_thermoelastic(exe, tmp),
            task_t4_buckling(exe, tmp),
            task_t5_plasticity(exe, tmp),
            task_t6_contact(exe, tmp),
        ]

    passed = sum(1 for t in tasks if t["passed"])
    summary = {
        "schema_version": "1",
        "mode": "scripted",
        "total": len(tasks),
        "passed": passed,
        "failed": len(tasks) - passed,
        "total_calls": sum(t["calls"] for t in tasks),
        "total_stdout_bytes": sum(t["stdout_bytes"] for t in tasks),
        "tasks": tasks,
    }
    text = json.dumps(summary, indent=2) + "\n"
    if args.out:
        outp = Path(args.out)
        outp.parent.mkdir(parents=True, exist_ok=True)
        outp.write_text(text)
    print(text, end="")
    if args.check and summary["failed"] > 0:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
