#!/usr/bin/env python3
"""Tier 1 Capstone: 3D Air-Cooled Heatsink CHT + Thermoelasticity and One-Way FSI.

Chains:
  1. gmsh STEP generation -> anvil geometry inspect -> anvil mesh generate (MSH 4.1 T10)
  2. vortex-cfd CHT / Steady -> vortex export-surface (fsi-cht-exchange-v1)
  3. crucible-fea thermoelastic / static via scripts/couple_fsi_cht.py
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path


def run_cmd(cmd: list[str], cwd: Path | None = None) -> subprocess.CompletedProcess:
    proc = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(
            f"command failed (exit {proc.returncode}): {' '.join(cmd)}\n"
            f"stdout:\n{proc.stdout}\nstderr:\n{proc.stderr}"
        )
    return proc


def run_json(cmd: list[str], cwd: Path | None = None) -> dict:
    proc = run_cmd(cmd, cwd=cwd)
    txt = proc.stdout.strip()
    if not txt:
        raise RuntimeError(f"empty stdout from {' '.join(cmd)}")
    return json.loads(txt)


def generate_heatsink_step(gmsh_bin: str, step_path: Path) -> None:
    geo_path = step_path.with_suffix(".geo")
    geo_path.write_text(
        'SetFactory("OpenCASCADE");\n'
        "Box(1) = {0.04, 0.0, 0.02, 0.08, 0.04, 0.04};\n"
        f'Save "{step_path}";\n',
        encoding="utf-8",
    )
    run_cmd([gmsh_bin, str(geo_path), "-0"])


def build_anvil_mesh(
    anvil_bin: str,
    gmsh_bin: str,
    crucible_bin: str,
    step_path: Path,
    mesh_out_dir: Path,
) -> Path:
    inspect_res = run_json([anvil_bin, "geometry", "inspect", str(step_path)])
    surfaces = inspect_res.get("surfaces", inspect_res.get("geometry", {}).get("surfaces", []))
    wetted_ids = []
    for s in surfaces:
        cy = s.get("centroid", [0.0, 0.0, 0.0])[1]
        if cy > 1e-4:
            wetted_ids.append(int(s["entity_id"]))
    if not wetted_ids:
        wetted_ids = [int(s["entity_id"]) for s in surfaces if abs(s.get("bbox_max", [0, 0, 0])[1]) > 1e-4]
    if not wetted_ids:
        raise RuntimeError(f"could not determine wetted_surface ids from inspect: {inspect_res}")

    spec_path = step_path.parent / "heatsink_mesh_spec.json"
    spec = {
        "schema_version": "1",
        "id": "heatsink_block",
        "geometry": str(step_path),
        "units": "m",
        "target": "crucible-fea",
        "dimension": 3,
        "element_order": 2,
        "output_format": "msh41",
        "element_size": 0.008,
        "min_size": 0.004,
        "max_size": 0.012,
        "groups": [
            {
                "name": "base_fixed",
                "dim": 2,
                "selector": {"kind": "plane", "axis": "y", "value": 0.0, "tol": 1e-4},
            },
            {
                "name": "wetted_surface",
                "dim": 2,
                "selector": {"kind": "entity_ids", "ids": wetted_ids},
            },
            {
                "name": "heatsink_solid",
                "dim": 3,
                "selector": {"kind": "all"},
            },
        ],
        "quality_gates": {
            "min_elements": 50,
            "require_all_groups_nonempty": True,
        },
    }
    spec_path.write_text(json.dumps(spec, indent=2), encoding="utf-8")

    plan_res = run_json([anvil_bin, "plan", str(spec_path), "--out", str(mesh_out_dir)])
    plan_hash = plan_res["plan_hash"]
    gen_res = run_json([
        anvil_bin, "mesh", "generate", str(spec_path),
        "--out", str(mesh_out_dir),
        "--approve", plan_hash,
    ])
    mesh_path = Path(gen_res.get("mesh", mesh_out_dir / "mesh.msh"))
    insp = run_json([crucible_bin, "inspect", str(mesh_path)])
    sets = insp["mesh"]["physical_sets"]["surface_sets"]
    if "base_fixed" not in sets or "wetted_surface" not in sets:
        raise RuntimeError(f"missing expected surface sets in {mesh_path}: {sets}")
    return mesh_path


def write_vortex_case(case_path: Path) -> None:
    case = {
        "id": "capstone_heatsink_channel",
        "name": "Air-Cooled Heatsink Block",
        "dimension": "D3",
        "backend": "GpuLbm",
        "grid": {
            "nx": 32,
            "ny": 16,
            "nz": 16,
            "lx": 0.16,
            "ly": 0.08,
            "lz": 0.08,
        },
        "fluid": {
            "reynolds": 200.0,
            "mach": 0.05,
            "gamma": 1.4,
            "t_ref": 298.15,
            "u_inflow": 0.05,
        },
        "geometry": [
            {
                "id": "geo-heatsink",
                "name": "Heatsink Block",
                "visible": True,
                "kind": {
                    "Box3D": {
                        "min": {"x": 0.04, "y": 0.0, "z": 0.02},
                        "max": {"x": 0.12, "y": 0.04, "z": 0.06},
                    }
                },
            }
        ],
        "boundaries": [
            {
                "id": "bc-inlet",
                "name": "West Inlet",
                "target_patch": "west",
                "kind": {"VelocityInlet": {"velocity": [0.05, 0.0, 0.0]}},
            },
            {
                "id": "bc-outlet",
                "name": "East Outlet",
                "target_patch": "east",
                "kind": {"PressureOutlet": {"p_gauge": 0.0}},
            },
        ],
        "thermal": {
            "ambient_temp": 298.15,
            "wall_temp": 353.15,
            "beta": 0.00335,
            "gravity": [0.0, -9.81, 0.0],
            "prandtl": 0.71,
            "delta_t_ref": 55.0,
            "u_phys": 2.0,
            "inlet_temp": 298.15,
        },
        "wall_treatment": "NoSlip",
        "inlet_profile": "Uniform",
    }
    case_path.write_text(json.dumps(case, indent=2), encoding="utf-8")


def run_vortex_and_export(
    vortex_bin: str,
    case_path: Path,
    analysis: str,
    steps: int,
    cfd_out_dir: Path,
    exchange_dir: Path,
) -> dict:
    job_path = cfd_out_dir.parent / f"vortex_{analysis}_job.json"
    job = {
        "schema_version": "1",
        "id": f"capstone_{analysis}",
        "name": f"Capstone {analysis}",
        "case": str(case_path),
        "analysis": analysis,
        "steps": steps,
        "timeout_secs": 120,
        "budget": {
            "backend": "cpu",
            "max_threads": 4,
            "unthrottled": False,
        },
    }
    job_path.write_text(json.dumps(job, indent=2), encoding="utf-8")
    run_json([vortex_bin, "check", str(job_path)])
    plan_res = run_json([vortex_bin, "plan", str(job_path), "--out", str(cfd_out_dir)])
    plan_hash = plan_res["plan_hash"]
    run_res = run_json([
        vortex_bin, "run", str(job_path),
        "--out", str(cfd_out_dir),
        "--approve", plan_hash,
    ])
    exp_res = run_json([
        vortex_bin, "export-surface", str(cfd_out_dir),
        "--surface", "wall",
        "--out", str(exchange_dir),
        "--json",
    ])
    return {"run": run_res, "export": exp_res}


def run_two_way_cht(
    work: Path,
    mesh_path: Path,
    vortex_bin: str,
    crucible_bin: str,
    couple_script: Path,
    max_iter: int = 6,
    tol: float = 1e-4,
) -> dict:
    """Aitken-relaxed two-way partitioned CHT + thermoelasticity coupling loop."""
    history = []
    prev_relaxed: list[float] | None = None
    prev_r: list[float] | None = None
    omega = 0.7
    wall_bundle_path: str | None = None
    converged = False
    final_rel = 1.0

    for k in range(1, max_iter + 1):
        case_k = work / f"heatsink_case_iter_{k}.json"
        write_vortex_case(case_k)
        if wall_bundle_path is not None:
            c_obj = json.loads(case_k.read_text(encoding="utf-8"))
            c_obj["thermal"]["wall_exchange_file"] = wall_bundle_path
            case_k.write_text(json.dumps(c_obj, indent=2), encoding="utf-8")

        cfd_dir = work / f"tw_cfd_{k}"
        cfd_ex = work / f"tw_ex_cfd_{k}"
        run_vortex_and_export(vortex_bin, case_k, "cht", 120, cfd_dir, cfd_ex)

        fea_dir = work / f"tw_fea_{k}"
        fea_job = work / f"tw_fea_job_{k}.json"
        fea_job.write_text(json.dumps({
            "schema_version": 1,
            "name": f"heatsink_tw_cht_{k}",
            "mesh": str(mesh_path),
            "units": "SI",
            "analysis": "thermoelastic",
            "material": {
                "E": 68.9e9,
                "nu": 0.33,
                "rho": 2700.0,
                "k": 167.0,
                "alpha": 2.36e-5,
                "thickness": 0.02,
            },
            "t_ref": 298.15,
            "solver": "auto",
            "boundary_conditions": [
                {"type": "constraint", "set": "base_fixed"},
                {"type": "temperature", "set": "base_fixed", "value": 353.15},
                {
                    "type": "convection",
                    "set": "wetted_surface",
                    "exchange_file": str(cfd_ex / "manifest.json"),
                    "exchange_max_distance_m": 0.03,
                },
            ],
            "resources": {"profile": "balanced"},
            "vtk": False,
        }, indent=2), encoding="utf-8")

        couple_res = run_json([
            sys.executable, str(couple_script),
            "--exchange", str(cfd_ex),
            "--fea-job", str(fea_job),
            "--crucible-bin", crucible_bin,
            "--out", str(fea_dir),
            "--approve",
        ])
        if couple_res.get("verdict") != "verified":
            raise RuntimeError(f"two-way iter {k} FEA did not verify: {couple_res}")

        solid_ex = work / f"tw_ex_solid_{k}"
        run_json([
            crucible_bin, "export-surface", str(fea_dir),
            "--set", "wetted_surface",
            "--out", str(solid_ex),
        ])
        solid_manifest = json.loads((solid_ex / "manifest.json").read_text(encoding="utf-8"))
        t_solid = [float(x) for x in solid_manifest["fields"]["temperature_k"]]

        if prev_relaxed is None:
            r_k = [0.0 for _ in t_solid]
            rel_err = 1.0
            t_relaxed = list(t_solid)
        else:
            r_k = [t_solid[i] - prev_relaxed[i] for i in range(len(t_solid))]
            max_t = max(abs(x) for x in t_solid) or 1.0
            rel_err = max(abs(x) for x in r_k) / max_t
            if prev_r is not None and k >= 3:
                dr = [r_k[i] - prev_r[i] for i in range(len(r_k))]
                denom = sum(d * d for d in dr)
                if denom > 1e-24:
                    num = sum(prev_r[i] * dr[i] for i in range(len(dr)))
                    omega = max(0.1, min(1.0, -omega * num / denom))
            t_relaxed = [prev_relaxed[i] + omega * r_k[i] for i in range(len(t_solid))]

        final_rel = rel_err
        metrics = couple_res.get("metrics", {})
        history.append({
            "iter": k,
            "omega": round(omega, 4),
            "rel_residual": rel_err,
            "min_temperature_k": metrics.get("min_temperature_k"),
            "max_temperature_k": metrics.get("max_temperature_k"),
            "max_von_mises_pa": metrics.get("max_von_mises_pa"),
        })

        relaxed_dir = work / f"tw_relaxed_{k}"
        relaxed_dir.mkdir(parents=True, exist_ok=True)
        solid_manifest["fields"]["temperature_k"] = t_relaxed
        (relaxed_dir / "manifest.json").write_text(json.dumps(solid_manifest, indent=2), encoding="utf-8")
        wall_bundle_path = str(relaxed_dir / "manifest.json")

        prev_relaxed = t_relaxed
        prev_r = r_k
        if k >= 2 and rel_err <= tol:
            converged = True
            break

    return {
        "converged": converged,
        "iterations": len(history),
        "final_rel_residual": final_rel,
        "history": history,
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run live cross-solver CHT+thermoelasticity and FSI capstone across anvil, vortex, and crucible."
    )
    parser.add_argument("--mode", choices=["all", "cht", "fsi", "two-way-cht"], default="all")
    parser.add_argument("--work-dir", default="/tmp/crucible_vortex_capstone")
    parser.add_argument("--anvil-bin", default="/Users/ajeet/Projects/Tools/anvil-mesh/target/debug/anvil")
    parser.add_argument("--vortex-bin", default="/Users/ajeet/Projects/Tools/vortex-cfd/target/debug/vortex")
    parser.add_argument("--crucible-bin", default="/Users/ajeet/Projects/Tools/crucible-fea/build/crucible")
    parser.add_argument("--gmsh-bin", default="/opt/homebrew/bin/gmsh")
    parser.add_argument("--keep-work-dir", action="store_true")
    args = parser.parse_args()

    work = Path(args.work_dir).resolve()
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)

    step_path = work / "heatsink_block.step"
    generate_heatsink_step(args.gmsh_bin, step_path)
    mesh_path = build_anvil_mesh(args.anvil_bin, args.gmsh_bin, args.crucible_bin, step_path, work / "mesh")

    case_path = work / "heatsink_case.json"
    write_vortex_case(case_path)

    couple_script = Path(__file__).resolve().parent / "couple_fsi_cht.py"
    report = {"status": "ok", "mesh": str(mesh_path)}

    if args.mode in ("all", "cht"):
        cht_cfd = work / "cfd_cht"
        cht_ex = work / "exchange_cht"
        cht_fea = work / "fea_cht"
        cfd_info = run_vortex_and_export(args.vortex_bin, case_path, "cht", 120, cht_cfd, cht_ex)
        fea_job = work / "heatsink_thermoelastic.json"
        fea_job.write_text(json.dumps({
            "schema_version": 1,
            "name": "heatsink_thermoelastic",
            "mesh": str(mesh_path),
            "units": "SI",
            "analysis": "thermoelastic",
            "material": {
                "E": 68.9e9,
                "nu": 0.33,
                "rho": 2700.0,
                "k": 167.0,
                "alpha": 2.36e-5,
                "thickness": 0.02,
            },
            "t_ref": 298.15,
            "solver": "auto",
            "boundary_conditions": [
                {"type": "constraint", "set": "base_fixed"},
                {"type": "temperature", "set": "base_fixed", "value": 353.15},
                {
                    "type": "convection",
                    "set": "wetted_surface",
                    "exchange_file": str(cht_ex / "manifest.json"),
                    "exchange_max_distance_m": 0.03,
                },
            ],
            "resources": {"profile": "balanced"},
            "vtk": False,
        }, indent=2), encoding="utf-8")
        couple_res = run_json([
            sys.executable, str(couple_script),
            "--exchange", str(cht_ex),
            "--fea-job", str(fea_job),
            "--crucible-bin", args.crucible_bin,
            "--out", str(cht_fea),
            "--approve",
        ])
        if couple_res.get("verdict") != "verified":
            raise RuntimeError(f"CHT thermoelasticity did not verify: {couple_res}")
        report["cht_thermoelastic"] = {
            "cfd_fields_hash": cfd_info["export"].get("fields_hash"),
            "verdict": couple_res.get("verdict"),
            "metrics": couple_res.get("metrics"),
            "report_html": couple_res.get("report_html"),
        }

    if args.mode in ("all", "fsi"):
        fsi_cfd = work / "cfd_steady"
        fsi_ex = work / "exchange_fsi"
        fsi_fea = work / "fea_fsi"
        cfd_info = run_vortex_and_export(args.vortex_bin, case_path, "steady", 120, fsi_cfd, fsi_ex)
        fea_job = work / "heatsink_fsi.json"
        fea_job.write_text(json.dumps({
            "schema_version": 1,
            "name": "heatsink_fsi",
            "mesh": str(mesh_path),
            "units": "SI",
            "analysis": "static",
            "material": {
                "E": 68.9e9,
                "nu": 0.33,
                "rho": 2700.0,
                "thickness": 0.02,
            },
            "solver": "auto",
            "boundary_conditions": [
                {"type": "constraint", "set": "base_fixed"},
                {
                    "type": "pressure",
                    "set": "wetted_surface",
                    "exchange_file": str(fsi_ex / "manifest.json"),
                    "exchange_max_distance_m": 0.015,
                },
                {
                    "type": "traction",
                    "set": "wetted_surface",
                    "exchange_file": str(fsi_ex / "manifest.json"),
                    "exchange_max_distance_m": 0.015,
                },
            ],
            "resources": {"profile": "balanced"},
            "vtk": False,
        }, indent=2), encoding="utf-8")
        couple_res = run_json([
            sys.executable, str(couple_script),
            "--exchange", str(fsi_ex),
            "--fea-job", str(fea_job),
            "--crucible-bin", args.crucible_bin,
            "--out", str(fsi_fea),
            "--approve",
        ])
        if couple_res.get("verdict") != "verified":
            raise RuntimeError(f"FSI static did not verify: {couple_res}")
        report["fsi_static"] = {
            "cfd_fields_hash": cfd_info["export"].get("fields_hash"),
            "verdict": couple_res.get("verdict"),
            "metrics": couple_res.get("metrics"),
            "report_html": couple_res.get("report_html"),
        }

    if args.mode == "two-way-cht":
        report["two_way_cht"] = run_two_way_cht(
            work, mesh_path, args.vortex_bin, args.crucible_bin, couple_script
        )

    print(json.dumps(report, indent=2))
    if not args.keep_work_dir:
        shutil.rmtree(work, ignore_errors=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
