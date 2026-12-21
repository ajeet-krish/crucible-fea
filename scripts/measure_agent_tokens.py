#!/usr/bin/env python3
"""Measure agent-facing CLI and MCP payload sizes against regression budgets.

Usage:
  python3 scripts/measure_agent_tokens.py
  python3 scripts/measure_agent_tokens.py --check
  python3 scripts/measure_agent_tokens.py --check --require-tokens
"""

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXE = os.path.join(REPO, "build", "crucible")

BUDGETS_BYTES = {
    "capabilities_compact": 12000,
    "capabilities_full": 25000,
    "run_summary": 8000,
    "result_summary": 6000,
    "check": 3000,
    "inspect": 2000,
    "inspect_scaffold": 9000,
    "validate": 1500,
    "plan": 3000,
    "report": 2000,
    "mcp_tools_list": 12000,
    "mcp_run_summary": 8000,
    "routine_workflow": 12000,
    "cold_workflow": 20000,
}

BUDGETS_TOKENS = {
    "capabilities_compact": 3000,
    "run_summary": 2500,
    "result_summary": 1000,
    "check": 500,
    "inspect_scaffold": 2500,
    "mcp_tools_list": 3000,
    "mcp_run_summary": 2500,
    "routine_workflow": 5800,
    "cold_workflow": 7700,
}

TOKENIZER = None


def tok(text):
    if TOKENIZER is None:
        return None
    return len(TOKENIZER.encode(text))


def run_cli(args, cwd=REPO):
    p = subprocess.run([EXE] + args, cwd=cwd, capture_output=True, text=True)
    return p.returncode, p.stdout


def mcp_session(job_path, run_dir):
    proc = subprocess.Popen(
        [EXE, "mcp"],
        cwd=REPO,
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        text=True,
    )

    def rpc(obj):
        proc.stdin.write(json.dumps(obj, separators=(",", ":")) + "\n")
        proc.stdin.flush()
        return proc.stdout.readline()

    responses = {}
    responses["tools_list"] = rpc({"jsonrpc": "2.0", "id": 1, "method": "tools/list"})
    plan_rc, plan_out = run_cli(["plan", job_path, "--out", run_dir, "--overwrite"])
    plan_hash = json.loads(plan_out)["plan_hash"] if plan_rc == 0 else ""
    responses["run"] = rpc(
        {
            "jsonrpc": "2.0",
            "id": 2,
            "method": "tools/call",
            "params": {
                "name": "run",
                "arguments": {
                    "job": job_path,
                    "approve": plan_hash,
                    "out": run_dir,
                    "overwrite": True,
                    "summary": True,
                },
            },
        }
    )
    proc.stdin.close()
    proc.terminate()
    try:
        proc.wait(timeout=3)
    except Exception:
        proc.kill()
    return responses


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--check", action="store_true", help="fail when a budget is exceeded"
    )
    ap.add_argument(
        "--require-tokens", action="store_true", help="fail if tiktoken is unavailable"
    )
    ap.add_argument("--json", action="store_true", help="print JSON results")
    args = ap.parse_args()

    global TOKENIZER
    try:
        import tiktoken

        TOKENIZER = tiktoken.get_encoding("o200k_base")
    except Exception:
        TOKENIZER = None
        if args.require_tokens:
            print("FAIL: tiktoken is required but not available", file=sys.stderr)
            return 2

    tmp = tempfile.mkdtemp(prefix="crucible_tokens_")
    results = {}
    failed = False
    try:
        run_dir = os.path.join(tmp, "run")
        mesh = os.path.join(REPO, "examples", "meshes", "lug_bracket.msh")
        ref_job = os.path.join(tmp, "reference_job.json")
        with open(ref_job, "w") as f:
            json.dump(
                {
                    "schema_version": 1,
                    "name": "reference_lug_static",
                    "mesh": mesh,
                    "units": "SI",
                    "analysis": "static",
                    "material": {
                        "E": 71700000000.0,
                        "nu": 0.33,
                        "rho": 2810.0,
                        "thickness": 0.016,
                    },
                    "solver": "auto",
                    "boundary_conditions": [
                        {"type": "constraint", "set": "fixed_base"},
                        {
                            "type": "force",
                            "set": "pin_bore",
                            "components": [0.0, -1000.0, 0.0],
                        },
                    ],
                    "acceptance_criteria": {
                        "source": "reference token gate",
                        "limits": [
                            {
                                "id": "disp",
                                "metric": "max_displacement_m",
                                "op": "<=",
                                "value": 1.0,
                            },
                            {
                                "id": "stress",
                                "metric": "max_von_mises_pa",
                                "op": "<=",
                                "value": 1.0e15,
                            },
                        ],
                    },
                    "resources": {"profile": "balanced"},
                    "vtk": False,
                },
                f,
                indent=2,
            )
        rc_p, out_p = run_cli(["plan", ref_job, "--out", run_dir, "--overwrite"])
        ref_hash = json.loads(out_p)["plan_hash"] if rc_p == 0 else ""
        commands = {
            "capabilities_compact": ["capabilities"],
            "capabilities_full": ["capabilities", "--all"],
            "inspect": ["inspect", mesh],
            "inspect_scaffold": ["inspect", mesh, "--scaffold"],
            "validate": ["validate", ref_job],
            "plan": ["plan", ref_job],
            "run_summary": [
                "run",
                ref_job,
                "--approve",
                ref_hash,
                "--out",
                run_dir,
                "--overwrite",
                "--summary",
            ],
            "result_summary": ["result", run_dir, "--summary"],
            "check": ["check", run_dir],
            "report": ["report", run_dir],
        }
        for name, cmd in commands.items():
            rc, out = run_cli(cmd)
            results[name] = {"rc": rc, "bytes": len(out.encode()), "tokens": tok(out)}
        responses = mcp_session(ref_job, os.path.join(tmp, "mcp_run"))
        for key, name in (("tools_list", "mcp_tools_list"), ("run", "mcp_run_summary")):
            text = responses[key]
            results[name] = {"bytes": len(text.encode()), "tokens": tok(text)}
            try:
                parsed = json.loads(text)
                if key == "run":
                    payload = parsed.get("result", {})
                    results[name]["single_copy"] = "structuredContent" not in payload
                    content = payload.get("content", [{}])[0].get("text", "")
                    results[name]["content_bytes"] = len(content.encode())
            except Exception:
                results[name]["single_copy"] = False
        # Workflow sums: routine path and cold-start path.
        routine_names = [
            "inspect",
            "validate",
            "plan",
            "run_summary",
            "result_summary",
            "check",
            "report",
        ]
        cold_names = ["capabilities_compact"] + routine_names
        for label, names in (
            ("routine_workflow", routine_names),
            ("cold_workflow", cold_names),
        ):
            results[label] = {
                "bytes": sum(results[n]["bytes"] for n in names),
                "tokens": (
                    sum(results[n]["tokens"] for n in names)
                    if TOKENIZER is not None
                    else None
                ),
            }
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    for name, r in results.items():
        reasons = []
        if name in BUDGETS_BYTES and r["bytes"] > BUDGETS_BYTES[name]:
            reasons.append(f"bytes {r['bytes']} > {BUDGETS_BYTES[name]}")
        if (
            name in BUDGETS_TOKENS
            and r.get("tokens") is not None
            and r["tokens"] > BUDGETS_TOKENS[name]
        ):
            reasons.append(f"tokens {r['tokens']} > {BUDGETS_TOKENS[name]}")
        if name == "mcp_run_summary" and not r.get("single_copy", False):
            reasons.append("MCP response is not single-copy")
        if name in commands and results[name].get("rc", 0) != 0:
            reasons.append(f"command exit code {results[name]['rc']}")
        r["ok"] = not reasons
        if reasons:
            failed = True
            r["failures"] = reasons

    if args.json:
        print(json.dumps(results, indent=2))
    else:
        print(
            f"tokenizer: {'tiktoken o200k_base' if TOKENIZER else 'unavailable (bytes only)'}"
        )
        for name, r in results.items():
            tok_s = str(r["tokens"]) if r.get("tokens") is not None else "n/a"
            status = "ok" if r.get("ok") else "FAIL"
            print(
                f"{name:22s} {status:4s} bytes={r['bytes']:6d} tokens={tok_s:>5s}"
                + (" " + "; ".join(r.get("failures", [])) if not r.get("ok") else "")
            )
    if args.check and failed:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
