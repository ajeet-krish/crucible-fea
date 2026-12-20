#!/usr/bin/env python3
"""Run deterministic synthetic scale benchmarks for T10, H8, thermal and modal.

Usage:
  python3 scripts/benchmark_scale.py
  python3 scripts/benchmark_scale.py --quick
"""

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXE = os.path.join(REPO, "build", "crucible")


def structured_hex(nx, ny, nz, L=1.0, H=0.25, W=0.1):
    xs = [L * i / nx for i in range(nx + 1)]
    ys = [H * j / ny for j in range(ny + 1)]
    zs = [W * k / nz for k in range(nz + 1)]

    def nid(i, j, k):
        return k * (ny + 1) * (nx + 1) + j * (nx + 1) + i

    nodes = []
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                nodes.append((xs[i], ys[j], zs[k]))
    elems = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                elems.append(
                    (
                        nid(i, j, k),
                        nid(i + 1, j, k),
                        nid(i + 1, j + 1, k),
                        nid(i, j + 1, k),
                        nid(i, j, k + 1),
                        nid(i + 1, j, k + 1),
                        nid(i + 1, j + 1, k + 1),
                        nid(i, j + 1, k + 1),
                    )
                )
    return nodes, elems


def hex_to_tet10(nodes, hexes):
    tets = []
    for h in hexes:
        tets.extend(
            [
                (h[0], h[1], h[2], h[6]),
                (h[0], h[2], h[3], h[6]),
                (h[0], h[3], h[7], h[6]),
                (h[0], h[7], h[4], h[6]),
                (h[0], h[4], h[5], h[6]),
                (h[0], h[5], h[1], h[6]),
            ]
        )
    nodes = list(nodes)
    mids = {}

    def mid(a, b):
        key = (a, b) if a < b else (b, a)
        if key in mids:
            return mids[key]
        pa, pb = nodes[a], nodes[b]
        idx = len(nodes)
        nodes.append(
            ((pa[0] + pb[0]) / 2.0, (pa[1] + pb[1]) / 2.0, (pa[2] + pb[2]) / 2.0)
        )
        mids[key] = idx
        return idx

    t10 = []
    for a, b, c, d in tets:
        # Gmsh ordering; loader swaps 8/9 to VTK/Abaqus ordering.
        t10.append(
            (
                a,
                b,
                c,
                d,
                mid(a, b),
                mid(b, c),
                mid(c, a),
                mid(a, d),
                mid(c, d),
                mid(b, d),
            )
        )
    return nodes, t10


def write_gmsh(path, nodes, elements, etype):
    with open(path, "w") as f:
        f.write("$MeshFormat\n4.1 0 8\n$EndMeshFormat\n")
        f.write("$Nodes\n")
        f.write(f"1 {len(nodes)} 1 {len(nodes)}\n")
        f.write(f"3 1 0 {len(nodes)}\n")
        f.write(" ".join(str(i + 1) for i in range(len(nodes))) + "\n")
        for x, y, z in nodes:
            f.write(f"{x:.17g} {y:.17g} {z:.17g}\n")
        f.write("$EndNodes\n$Elements\n")
        f.write(f"1 {len(elements)} 1 {len(elements)}\n")
        f.write(f"3 1 {etype} {len(elements)}\n")
        for i, e in enumerate(elements):
            f.write(f"{i + 1} " + " ".join(str(n + 1) for n in e) + "\n")
        f.write("$EndElements\n")


def boundary_indices(nodes, axis, value, tol=1e-9):
    return [i for i, p in enumerate(nodes) if abs(p[axis] - value) < tol]


def run_case(case, tmp, timeout_s):
    out_dir = os.path.join(tmp, "runs", case["name"])
    cmd = [EXE, "run", case["job"], "--out", out_dir, "--overwrite", "--summary"]
    if case.get("profile"):
        cmd += ["--profile", case["profile"]]
    t0 = time.time()
    try:
        p = subprocess.run(
            cmd, cwd=tmp, capture_output=True, text=True, timeout=timeout_s
        )
    except subprocess.TimeoutExpired:
        return {"name": case["name"], "ok": False, "error": "timeout"}
    wall = time.time() - t0
    result = {"name": case["name"], "exit_code": p.returncode, "wall_s": round(wall, 2)}
    try:
        summary = json.loads(p.stdout)
        result["verdict"] = summary.get("verdict")
        result["tokens_bytes"] = len(p.stdout.encode())
        result["error"] = summary.get("error")
    except Exception:
        result["error"] = p.stdout[:300] + p.stderr[:300]
    rp = os.path.join(out_dir, "result.json")
    if os.path.exists(rp):
        with open(rp) as f:
            full = json.load(f)
        solver = full.get("solver") or {}
        result["solver"] = {
            "used": solver.get("used"),
            "preconditioner": solver.get("preconditioner"),
            "algorithm": solver.get("algorithm"),
            "iterations": solver.get("iterations"),
            "inner_iterations": solver.get("inner_iterations"),
        }
        res = full.get("resources") or {}
        result["peak_rss_mb"] = res.get("peak_rss_mb")
        result["estimated_peak_mb"] = res.get("estimated_peak_mb")
        result["fields_hash"] = full.get("fields_hash")
    result["ok"] = result.get("exit_code") == 0 and result.get("verdict") == "verified"
    return result


def make_job(
    defs,
    name,
    mesh_name,
    mesh_path,
    analysis,
    nodes,
    build_extra=None,
    profile="balanced",
):
    if analysis in ("static", "modal"):
        fixed = boundary_indices(nodes, 0, 0.0)
        if analysis == "static":
            load = [
                i
                for i, p in enumerate(nodes)
                if abs(p[0] - 1.0) < 1e-9 and abs(p[1] - 0.25) < 1e-9
            ]
            fz = -1000.0 / max(1, len(load))
            bcs = [
                {"type": "constraint", "nodes": fixed},
                {"type": "force", "nodes": load, "components": [0.0, 0.0, fz]},
            ]
        else:
            bcs = [{"type": "constraint", "nodes": fixed}]
        job = {
            "schema_version": 1,
            "name": name,
            "mesh": os.path.basename(mesh_path),
            "units": "SI",
            "analysis": analysis,
            "material": {"E": 2.0e11, "nu": 0.3, "rho": 7800.0, "thickness": 0.01},
            "boundary_conditions": bcs,
            "resources": {"profile": profile},
            "vtk": False,
        }
        if analysis == "modal":
            job["modal_modes"] = 5
    else:
        fixed = boundary_indices(nodes, 0, 0.0)
        job = {
            "schema_version": 1,
            "name": name,
            "mesh": os.path.basename(mesh_path),
            "units": "SI",
            "analysis": "thermal",
            "material": {"k": 45.0, "rho": 7800.0, "thickness": 0.01},
            "heat_source": 100000.0,
            "boundary_conditions": [
                {"type": "temperature", "nodes": fixed, "value": 300.0}
            ],
            "resources": {"profile": profile},
            "vtk": False,
        }
    if build_extra:
        build_extra(job)
    path = os.path.join(os.path.dirname(mesh_path), name + ".json")
    with open(path, "w") as f:
        json.dump(job, f, indent=2)
    return path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--quick", action="store_true", help="skip the 110k modal balanced-profile case"
    )
    ap.add_argument("--timeout", type=float, default=600.0)
    args = ap.parse_args()
    tmp = tempfile.mkdtemp(prefix="crucible_scale_")
    cases = []
    try:
        # T10 g16: 217k DOF static.
        for name, n1, analysis, profile in [
            ("t10_static_217k", 16, "static", "balanced"),
            ("t10_thermal_147k", 14, "thermal", "balanced"),
        ]:
            nx, ny, nz = 4 * n1, n1, max(1, n1 // 2)
            nodes, hexes = structured_hex(nx, ny, nz)
            tnodes, tets = hex_to_tet10(nodes, hexes)
            mesh = os.path.join(tmp, name + ".msh")
            write_gmsh(mesh, tnodes, tets, 11)
            job = make_job(
                None, name, name + ".msh", mesh, analysis, tnodes, profile=profile
            )
            cases.append({"name": name, "job": job, "profile": None})
        # H8 g32: 217k DOF static.
        nx, ny, nz = 128, 32, 16
        nodes, hexes = structured_hex(nx, ny, nz)
        mesh = os.path.join(tmp, "h8_static_217k.msh")
        write_gmsh(mesh, nodes, hexes, 5)
        job = make_job(
            None, "h8_static_217k", "h8_static_217k.msh", mesh, "static", nodes
        )
        cases.append({"name": "h8_static_217k", "job": job})
        # Modal 110.6k DOF T10 5-mode cantilever under the balanced profile,
        # using the iterative shift-invert subspace path with IC(0) CG.
        if not args.quick:
            nx, ny, nz = 52, 13, 6

            def modal_extra(job):
                job["solver"] = "cg"
                job["modal_modes"] = 5

            nodes, hexes = structured_hex(nx, ny, nz)
            tnodes, tets = hex_to_tet10(nodes, hexes)
            mesh = os.path.join(tmp, "t10_modal_110k.msh")
            write_gmsh(mesh, tnodes, tets, 11)
            job = make_job(
                None,
                "t10_modal_110k",
                "t10_modal_110k.msh",
                mesh,
                "modal",
                tnodes,
                profile="balanced",
                build_extra=modal_extra,
            )
            cases.append(
                {"name": "t10_modal_110k", "job": job, "profile": "balanced"}
            )
        results = []
        for c in cases:
            r = run_case(c, tmp, args.timeout)
            results.append(r)
            print(json.dumps(r), flush=True)
            if not r.get("ok"):
                print(f"FAIL scale benchmark {r['name']}", file=sys.stderr)
                return 1
            if r["name"] == "t10_modal_110k":
                solver = r.get("solver") or {}
                if (
                    solver.get("used") != "cg"
                    or solver.get("algorithm") != "iterative_shift_invert_subspace"
                ):
                    print(
                        f"FAIL scale benchmark modal did not use iterative shift-invert: {solver}",
                        file=sys.stderr,
                    )
                    return 1
        print(f"scale benchmarks passed: {len(results)} cases")
        return 0
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
