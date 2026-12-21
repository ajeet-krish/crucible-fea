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


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run live cross-solver CHT+thermoelasticity and FSI capstone across anvil, vortex, and crucible."
    )
    parser.add_argument("--mode", choices=["all", "cht", "fsi"], default="all")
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

    print(json.dumps(report, indent=2))
    if not args.keep_work_dir:
        shutil.rmtree(work, ignore_errors=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
