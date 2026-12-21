#!/usr/bin/env python3
"""Measure wall time, peak RSS and observed thread count for CrucibleFEA jobs.

Usage:
  python3 scripts/measure_resources.py --quick
  python3 scripts/measure_resources.py --write scripts/resource-baseline.json
  python3 scripts/measure_resources.py --baseline scripts/resource-baseline.json
"""

import argparse
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
THREAD_CAP = 5  # replaced by capabilities at runtime; sampled with +1 tolerance


def detect_thread_cap() -> int:
    try:
        raw = subprocess.check_output(
            [os.path.join(REPO, "build", "crucible"), "capabilities"], text=True
        )
        data = json.loads(raw)
        return int(data["profiles"]["balanced"]["threads"])
    except Exception:
        return THREAD_CAP


CASES = [
    {
        "name": "cli_lug_static_eigen",
        "cmd": ["build/crucible", "run", "examples/jobs/lug_static.json"],
        "cli_out": True,
        "timeout_s": 120,
    },
    {
        "name": "cli_lug_cg_ic0",
        "cmd": ["build/crucible", "run", "examples/jobs/lug_cg.json"],
        "cli_out": True,
        "timeout_s": 120,
    },
    {
        "name": "cli_lug_modal",
        "cmd": ["build/crucible", "run", "examples/jobs/lug_modal.json"],
        "cli_out": True,
        "timeout_s": 120,
    },
    {
        "name": "cli_lug_thermal",
        "cmd": ["build/crucible", "run", "examples/jobs/lug_thermal.json"],
        "cli_out": True,
        "timeout_s": 120,
    },
]


def thread_count(pid: int) -> int:
    if sys.platform == "darwin":
        import subprocess

        try:
            out = subprocess.check_output(
                ["ps", "-M", "-p", str(pid)], stderr=subprocess.DEVNULL, text=True
            )
            return max(0, len(out.strip().splitlines()) - 1)
        except Exception:
            return 0
    try:
        return len(os.listdir(f"/proc/{pid}/task"))
    except Exception:
        return 0


def run_case(case: dict, tmp: str) -> dict:
    cmd = list(case["cmd"])
    out_dir = None
    if case.get("cli_out"):
        out_dir = os.path.join(tmp, case["name"])
        cmd += ["--out", out_dir, "--overwrite"]
        if len(cmd) >= 3 and cmd[1] == "run":
            import subprocess as sp
            plan_out = sp.check_output(
                [cmd[0], "plan", cmd[2], "--out", out_dir, "--overwrite"],
                cwd=REPO, text=True
            )
            ph = json.loads(plan_out)["plan_hash"]
            cmd += ["--approve", ph]
    log_path = os.path.join(tmp, case["name"] + ".log")
    timeout = float(case.get("timeout_s", 120))

    start = time.monotonic()
    pid = os.fork()
    if pid == 0:
        try:
            os.chdir(REPO)
            fd = os.open(log_path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
            os.dup2(fd, 1)
            os.dup2(fd, 2)
            if fd > 2:
                os.close(fd)
            devnull = os.open(os.devnull, os.O_RDONLY)
            os.dup2(devnull, 0)
            if devnull > 2:
                os.close(devnull)
            os.execvp(cmd[0], cmd)
        except Exception:
            pass
        os._exit(127)

    max_threads = 0
    timed_out = False
    status = 0
    ru = None
    while True:
        wpid, status, rusage = os.wait4(pid, os.WNOHANG)
        if wpid == pid:
            ru = rusage
            break
        threads = thread_count(pid)
        if threads > max_threads:
            max_threads = threads
        if time.monotonic() - start > timeout:
            timed_out = True
            try:
                os.kill(pid, 9)
            except ProcessLookupError:
                pass
            wpid, status, rusage = os.wait4(pid, 0)
            ru = rusage
            break
        time.sleep(0.05)

    wall = time.monotonic() - start
    if timed_out:
        exit_code = -9
    elif os.WIFEXITED(status):
        exit_code = os.WEXITSTATUS(status)
    else:
        exit_code = -os.WTERMSIG(status)
    if ru is None:
        rss_bytes = 0
    elif sys.platform == "darwin":
        rss_bytes = int(ru.ru_maxrss)
    else:
        rss_bytes = int(ru.ru_maxrss) * 1024
    return {
        "name": case["name"],
        "command": " ".join(cmd).replace(tmp, "$TMP"),
        "exit_code": exit_code,
        "wall_s": round(wall, 3),
        "peak_rss_mb": round(rss_bytes / (1024 * 1024), 1),
        "max_threads": max_threads,
        "output_tail": os.path.basename(out_dir) if out_dir else "",
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="only run CLI lug cases")
    ap.add_argument("--write", help="write baseline JSON to this path")
    ap.add_argument("--baseline", help="compare against baseline JSON")
    args = ap.parse_args()

    global THREAD_CAP
    THREAD_CAP = detect_thread_cap()
    cases = [c for c in CASES if c["name"].startswith("cli_")] if args.quick else CASES
    tmp = tempfile.mkdtemp(prefix="crucible_resources_")
    results = []
    try:
        for case in cases:
            r = run_case(case, tmp)
            results.append(r)
            print(
                f"{r['name']:24s} exit={r['exit_code']:3d} wall={r['wall_s']:8.3f}s "
                f"peak_rss={r['peak_rss_mb']:8.1f}MB max_threads={r['max_threads']:2d}"
            )
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    hard_thread_limit = THREAD_CAP + 1
    for r in results:
        if r["exit_code"] != 0:
            print(f"FAIL {r['name']}: exit code {r['exit_code']}", file=sys.stderr)
            return 1
        if r["max_threads"] > hard_thread_limit:
            print(
                f"FAIL {r['name']}: observed {r['max_threads']} threads, cap is {THREAD_CAP}",
                file=sys.stderr,
            )
            return 1

    if args.write:
        data = {
            "machine": {"platform": sys.platform, "thread_cap": THREAD_CAP},
            "cases": results,
        }
        with open(args.write, "w") as f:
            json.dump(data, f, indent=2)
            f.write("\n")
        print(f"wrote {args.write}")

    if args.baseline:
        with open(args.baseline) as f:
            base = {c["name"]: c for c in json.load(f)["cases"]}
        failed = False
        for r in results:
            b = base.get(r["name"])
            if not b:
                continue
            rss_limit = math.ceil(b["peak_rss_mb"] * 1.5 + 25)
            wall_limit = b["wall_s"] * 2.5 + 1.0
            if r["peak_rss_mb"] > rss_limit:
                print(
                    f"FAIL {r['name']}: peak RSS {r['peak_rss_mb']} MB > {rss_limit} MB",
                    file=sys.stderr,
                )
                failed = True
            if r["wall_s"] > wall_limit:
                print(
                    f"FAIL {r['name']}: wall {r['wall_s']} s > {wall_limit} s",
                    file=sys.stderr,
                )
                failed = True
        if failed:
            return 1
        print("baseline check passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
