"""Thin Python wrapper over the CrucibleFEA CLI JSON contract.

The wrapper forwards calls to the ``crucible`` executable and parses its JSON.
It adds no validation rules of its own: schemas, verification, exit codes and
error shapes come from the CLI.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import json
import os
from pathlib import Path
import shutil
import subprocess
from typing import Any, Dict, List, Optional, Sequence

__all__ = [
    "Crucible",
    "CrucibleError",
    "RunOutcome",
    "CheckOutcome",
    "__version__",
]

__version__ = "1.0.0"


class CrucibleError(RuntimeError):
    """A CLI call returned a nonzero exit code or unparseable output."""

    def __init__(
        self,
        message: str,
        *,
        exit_code: int,
        code: str = "",
        field: str = "",
        hint: str = "",
        payload: Optional[Dict[str, Any]] = None,
        stdout: str = "",
        stderr: str = "",
    ) -> None:
        super().__init__(message)
        self.exit_code = exit_code
        self.code = code
        self.field = field
        self.hint = hint
        self.payload = payload if payload is not None else {}
        self.stdout = stdout
        self.stderr = stderr

    @classmethod
    def from_response(
        cls, exit_code: int, payload: Dict[str, Any], stdout: str, stderr: str
    ) -> "CrucibleError":
        error = payload.get("error") if isinstance(payload, dict) else None
        if not isinstance(error, dict):
            error = {}
        code = str(error.get("code", ""))
        message = str(error.get("message") or f"crucible exited with code {exit_code}")
        return cls(
            message,
            exit_code=exit_code,
            code=code,
            field=str(error.get("field", "")),
            hint=str(error.get("hint", "")),
            payload=payload,
            stdout=stdout,
            stderr=stderr,
        )


@dataclass
class RunOutcome:
    """Typed view of a ``run`` or ``result`` response payload."""

    exit_code: int
    status: str = ""
    verdict: str = ""
    name: str = ""
    analysis: str = ""
    fields_hash: str = ""
    results: Dict[str, Any] = field(default_factory=dict)
    verification: Dict[str, Any] = field(default_factory=dict)
    failed_checks: List[str] = field(default_factory=list)
    caveats: List[Any] = field(default_factory=list)
    acceptance: Dict[str, Any] = field(default_factory=dict)
    solver: Dict[str, Any] = field(default_factory=dict)
    resources: Dict[str, Any] = field(default_factory=dict)
    output_dir: str = ""
    error_code: str = ""
    error_message: str = ""
    raw: Dict[str, Any] = field(default_factory=dict)

    @classmethod
    def from_response(cls, exit_code: int, payload: Dict[str, Any]) -> "RunOutcome":
        payload = payload if isinstance(payload, dict) else {}
        verification = payload.get("verification")
        if not isinstance(verification, dict):
            verification = {}
        checks = verification.get("checks", [])
        failed: List[str] = []
        if isinstance(checks, list):
            for check in checks:
                if isinstance(check, dict) and check.get("status") != "pass":
                    failed.append(str(check.get("id", "")))
        for item in payload.get("failed_checks", []) or []:
            if str(item) not in failed:
                failed.append(str(item))
        caveats = verification.get("caveats", [])
        if not isinstance(caveats, list):
            caveats = []
        for key in ("caveats",):
            extra = payload.get(key)
            if isinstance(extra, list):
                caveats = list(caveats) + [c for c in extra if c not in caveats]
        error = payload.get("error")
        error_code = ""
        error_message = ""
        if isinstance(error, dict):
            error_code = str(error.get("code", ""))
            error_message = str(error.get("message", ""))
        return cls(
            exit_code=exit_code,
            status=str(payload.get("status", "")),
            verdict=str(payload.get("verdict", "")),
            name=str(payload.get("name", "")),
            analysis=str(payload.get("analysis", "")),
            fields_hash=str(payload.get("fields_hash", "")),
            results=payload.get("results", {})
            if isinstance(payload.get("results"), dict)
            else {},
            verification=verification,
            failed_checks=failed,
            caveats=caveats,
            acceptance=payload.get("acceptance", {})
            if isinstance(payload.get("acceptance"), dict)
            else {},
            solver=payload.get("solver", {})
            if isinstance(payload.get("solver"), dict)
            else {},
            resources=payload.get("resources", {})
            if isinstance(payload.get("resources"), dict)
            else {},
            output_dir=str(payload.get("output_dir", "")),
            error_code=error_code,
            error_message=error_message,
            raw=payload,
        )


@dataclass
class CheckOutcome:
    """Typed view of ``crucible check`` with exit 0 pass, 1 fail/unknown."""

    exit_code: int
    status: str = ""
    outcome: str = ""
    verdict: str = ""
    fields_hash: str = ""
    acceptance: Dict[str, Any] = field(default_factory=dict)
    run_dir: str = ""
    raw: Dict[str, Any] = field(default_factory=dict)

    @classmethod
    def from_response(cls, exit_code: int, payload: Dict[str, Any]) -> "CheckOutcome":
        payload = payload if isinstance(payload, dict) else {}
        return cls(
            exit_code=exit_code,
            status=str(payload.get("status", "")),
            outcome=str(payload.get("outcome", "")),
            verdict=str(payload.get("verdict", "")),
            fields_hash=str(payload.get("fields_hash", "")),
            acceptance=payload.get("acceptance", {})
            if isinstance(payload.get("acceptance"), dict)
            else {},
            run_dir=str(payload.get("run_dir", "")),
            raw=payload,
        )


class Crucible:
    """Synchronous wrapper around the CrucibleFEA CLI contract."""

    def __init__(self, executable: Optional[str] = None) -> None:
        self.executable = executable or self._resolve_executable()

    @staticmethod
    def _resolve_executable() -> str:
        env = os.environ.get("CRUCIBLE_EXE")
        if env:
            return env
        bundled = Path(__file__).resolve().parent / "bin" / "crucible"
        if bundled.is_file():
            return str(bundled)
        repo_exe = Path(__file__).resolve().parents[2] / "build" / "crucible"
        if repo_exe.is_file():
            return str(repo_exe)
        found = shutil.which("crucible")
        if found:
            return found
        return "crucible"

    def _run_raw(self, args: Sequence[str]) -> tuple[int, str, str, Dict[str, Any]]:
        cmd = [self.executable] + [str(a) for a in args]
        try:
            proc = subprocess.run(cmd, capture_output=True, text=True)
        except OSError as exc:
            raise CrucibleError(
                f"cannot execute crucible CLI '{self.executable}': {exc}",
                exit_code=127,
                code="exec_error",
            ) from exc
        stdout = proc.stdout or ""
        stderr = proc.stderr or ""
        try:
            payload = json.loads(stdout)
        except json.JSONDecodeError as exc:
            payload = {}
            if proc.returncode == 0:
                raise CrucibleError(
                    "crucible CLI returned success without JSON output",
                    exit_code=proc.returncode,
                    code="parse_error",
                    stdout=stdout,
                    stderr=stderr,
                ) from exc
        if not isinstance(payload, dict):
            payload = {}
        return proc.returncode, stdout, stderr, payload

    def call(self, *args: Any, check: bool = True) -> Dict[str, Any]:
        """Run a CLI command and return parsed JSON; raise on nonzero unless check=False."""
        rc, stdout, stderr, payload = self._run_raw(args)
        if rc != 0 and check:
            raise CrucibleError.from_response(rc, payload, stdout, stderr)
        if not payload and rc != 0:
            raise CrucibleError(
                f"crucible exited with code {rc}",
                exit_code=rc,
                stdout=stdout,
                stderr=stderr,
            )
        return payload

    def version(self) -> Dict[str, Any]:
        return self.call("version")

    def capabilities(
        self, *, all_sections: bool = False, section: Optional[str] = None
    ) -> Dict[str, Any]:
        args: List[str] = ["capabilities"]
        if all_sections:
            args.append("--all")
        if section:
            args += ["--section", section]
        return self.call(*args)

    def inspect(self, mesh: str, *, scaffold: bool = False) -> Dict[str, Any]:
        args = ["inspect", mesh]
        if scaffold:
            args.append("--scaffold")
        return self.call(*args)

    @staticmethod
    def _job_flags(
        *,
        out: Optional[str] = None,
        overwrite: bool = False,
        profile: Optional[str] = None,
        threads: Optional[int] = None,
        memory_mb: Optional[int] = None,
        timeout_s: Optional[float] = None,
        force_budget: bool = False,
        experimental: bool = False,
    ) -> List[str]:
        args: List[str] = []
        if out is not None:
            args += ["--out", str(out)]
        if overwrite:
            args.append("--overwrite")
        if profile is not None:
            args += ["--profile", str(profile)]
        if threads is not None:
            args += ["--threads", str(threads)]
        if memory_mb is not None:
            args += ["--memory-mb", str(memory_mb)]
        if timeout_s is not None:
            args += ["--timeout-s", str(timeout_s)]
        if force_budget:
            args.append("--force-budget")
        if experimental:
            args.append("--experimental")
        return args

    def validate(self, job: str, **overrides: Any) -> Dict[str, Any]:
        return self.call("validate", job, *self._job_flags(**overrides))

    def plan(self, job: str, **overrides: Any) -> Dict[str, Any]:
        return self.call("plan", job, *self._job_flags(**overrides))

    def _run_outcome(self, args: Sequence[str], *, check: bool) -> RunOutcome:
        rc, stdout, stderr, payload = self._run_raw(args)
        outcome = RunOutcome.from_response(rc, payload)
        if rc != 0 and check:
            raise CrucibleError.from_response(rc, payload, stdout, stderr)
        if not payload and rc != 0:
            raise CrucibleError(
                f"crucible exited with code {rc}",
                exit_code=rc,
                stdout=stdout,
                stderr=stderr,
            )
        return outcome

    def run(
        self,
        job: str,
        *,
        approve: Optional[str] = None,
        summary: bool = False,
        check: bool = True,
        **overrides: Any,
    ) -> RunOutcome:
        if approve is None:
            plan_res = self.plan(job, **overrides)
            approve = str(plan_res.get("plan_hash", ""))
        args: List[str] = ["run", job, "--approve", approve]
        args += self._job_flags(**overrides)
        if summary:
            args.append("--summary")
        return self._run_outcome(args, check=check)

    def result(
        self, run_dir: str, *, summary: bool = False, check: bool = True
    ) -> RunOutcome:
        args: List[str] = ["result", run_dir]
        if summary:
            args.append("--summary")
        return self._run_outcome(args, check=check)

    def check(self, run_dir: str) -> CheckOutcome:
        rc, stdout, stderr, payload = self._run_raw(["check", run_dir])
        if rc not in (0, 1) or not payload:
            raise CrucibleError.from_response(rc, payload, stdout, stderr)
        return CheckOutcome.from_response(rc, payload)

    def report(self, run_dir: str) -> Dict[str, Any]:
        return self.call("report", run_dir)

    def status(self, path: str) -> Dict[str, Any]:
        return self.call("status", path)

    def vv(self, *, run: bool = False) -> Dict[str, Any]:
        args = ["vv"]
        if run:
            args.append("--run")
        return self.call(*args)

    def convergence(self, manifest: str) -> Dict[str, Any]:
        return self.call("convergence", manifest, check=False)

    def batch(self, manifest: str) -> Dict[str, Any]:
        return self.call("batch", manifest)


def cli_main() -> int:
    """Entry point forwarding CLI arguments to the resolved crucible binary."""
    import sys

    exe = Crucible._resolve_executable()
    proc = subprocess.run([exe] + sys.argv[1:])
    raise SystemExit(proc.returncode)
