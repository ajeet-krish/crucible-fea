#!/usr/bin/env python3
"""Orchestrate one-way FSI/CHT coupling via fsi-cht-exchange-v1 bundles."""

import argparse
import json
import subprocess
import sys
from pathlib import Path


def run_json_cmd(cmd: list[str], allow_exit_8: bool = False) -> tuple[int, dict]:
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    try:
        payload = json.loads(proc.stdout.strip()) if proc.stdout.strip() else {}
    except json.JSONDecodeError as exc:
        raise RuntimeError(
            f"command {' '.join(cmd)} did not emit valid JSON: {exc}\n"
            f"stdout={proc.stdout}\nstderr={proc.stderr}"
        ) from exc
    if proc.returncode != 0 and not (allow_exit_8 and proc.returncode == 8):
        raise RuntimeError(
            f"command {' '.join(cmd)} failed (exit {proc.returncode}): "
            f"{json.dumps(payload, indent=2)}"
        )
    return proc.returncode, payload


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Orchestrate one-way FSI/CHT coupling from an fsi-cht-exchange-v1 bundle into CrucibleFEA."
    )
    parser.add_argument("--exchange", help="Path to existing fsi-cht-exchange-v1 bundle directory or manifest.json")
    parser.add_argument("--vortex-run", help="Optional vortex-cfd run directory to export surface from")
    parser.add_argument("--surface", help="Surface/patch name for vortex export-surface")
    parser.add_argument("--vortex-bin", default="vortex", help="Path to vortex CLI binary")
    parser.add_argument("--fea-job", required=True, help="Path to CrucibleFEA job JSON")
    parser.add_argument("--crucible-bin", default="crucible", help="Path to crucible CLI binary")
    parser.add_argument("--out", help="Optional CrucibleFEA output directory override")
    parser.add_argument("--approve", action="store_true", help="Execute run --approve <plan_hash> and report")
    args = parser.parse_args()

    if args.vortex_run:
        if not args.surface:
            print(json.dumps({"status": "error", "message": "--surface is required with --vortex-run"}))
            return 2
        bundle_dir = args.exchange or str(Path(args.vortex_run) / f"exchange_{args.surface}")
        run_json_cmd([
            args.vortex_bin,
            "export-surface",
            args.vortex_run,
            "--surface",
            args.surface,
            "--out",
            bundle_dir,
        ])
    elif not args.exchange:
        print(json.dumps({"status": "error", "message": "provide --exchange or --vortex-run"}))
        return 2

    validate_cmd = [args.crucible_bin, "validate", args.fea_job]
    _, check_res = run_json_cmd(validate_cmd)

    plan_cmd = [args.crucible_bin, "plan", args.fea_job]
    if args.out:
        plan_cmd.extend(["--out", args.out])
    _, plan_res = run_json_cmd(plan_cmd)

    plan_hash = plan_res.get("plan_hash", "")
    summary = {
        "status": "ok",
        "stage": "planned",
        "plan_hash": plan_hash,
        "check_valid": check_res.get("valid", False),
        "assumptions": plan_res.get("assumptions", []),
        "confirmations_needed": plan_res.get("confirmations_needed", []),
    }

    if not args.approve:
        print(json.dumps(summary, indent=2))
        return 0

    run_cmd = [args.crucible_bin, "run", args.fea_job, "--approve", plan_hash, "--summary"]
    if args.out:
        run_cmd.extend(["--out", args.out])
    rc, run_res = run_json_cmd(run_cmd, allow_exit_8=True)
    out_dir = run_res.get("output_dir", plan_res.get("output_dir", ""))

    report_res = {}
    if out_dir and Path(out_dir).exists():
        _, report_res = run_json_cmd([args.crucible_bin, "report", out_dir])

    summary["stage"] = "completed"
    summary["run_exit_code"] = rc
    summary["verdict"] = run_res.get("verdict")
    summary["output_dir"] = out_dir
    summary["metrics"] = run_res.get("results", run_res.get("metrics", {}))
    if report_res:
        summary["report_md"] = report_res.get("report_md")
        summary["report_html"] = report_res.get("report_html")
    print(json.dumps(summary, indent=2))
    return rc


if __name__ == "__main__":
    sys.exit(main())
