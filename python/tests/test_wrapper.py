import json
import os
from pathlib import Path
import sys
import tempfile
import unittest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "python"))

from crucible_fea import Crucible, CrucibleError, RunOutcome  # noqa: E402

EXE = os.environ.get("CRUCIBLE_EXE", str(REPO / "build" / "crucible"))
MESH = REPO / "examples" / "meshes" / "lug_bracket.msh"


@unittest.skipUnless(Path(EXE).is_file(), f"crucible executable not found at {EXE}")
class WrapperTest(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory(prefix="crucible_py_")
        self.tmp = Path(self._tmp.name)
        self.api = Crucible(EXE)

    def tearDown(self):
        self._tmp.cleanup()

    def write_job(self, name, *, acceptance=True, extra=None, mesh=None, out=None):
        job = {
            "schema_version": 1,
            "name": name,
            "mesh": str(mesh if mesh is not None else MESH),
            "units": "SI",
            "analysis": "static",
            "material": {"E": 7.17e10, "nu": 0.33, "rho": 2810.0, "thickness": 0.016},
            "boundary_conditions": [
                {"type": "constraint", "set": "fixed_base"},
                {"type": "force", "set": "pin_bore", "components": [0, -1000, 0]},
            ],
            "resources": {"profile": "balanced"},
            "vtk": False,
        }
        if out is not None:
            job["output_dir"] = str(out)
        if acceptance:
            job["acceptance_criteria"] = {
                "source": "wrapper reference test",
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
                        "value": 1e15,
                    },
                ],
            }
        if extra:
            job.update(extra)
        path = self.tmp / f"{name}.json"
        path.write_text(json.dumps(job, indent=2))
        return path

    def test_scaffold_validates_and_plans(self):
        info = self.api.inspect(str(MESH), scaffold=True)
        self.assertEqual(info["status"], "ok")
        scaffold = info["scaffold"]
        self.assertIn("static", scaffold["analysis_options"])
        self.assertIn("fixed_base", scaffold["selectors"]["node"])
        template = scaffold["job_template"]
        template_path = self.tmp / "scaffold_job.json"
        template_path.write_text(json.dumps(template, indent=2))
        validated = self.api.validate(str(template_path))
        self.assertTrue(validated["valid"])
        planned = self.api.plan(str(template_path))
        self.assertEqual(planned["status"], "ok")
        self.assertIn("budget", planned)

    def test_run_result_check_report_and_status(self):
        out = self.tmp / "run"
        job = self.write_job("reference", out=out)
        run = self.api.run(str(job), out=str(out), overwrite=True, summary=True)
        self.assertIsInstance(run, RunOutcome)
        self.assertEqual(run.exit_code, 0)
        self.assertEqual(run.verdict, "verified")
        self.assertEqual(run.status, "ok")
        self.assertTrue(run.fields_hash.startswith("sha256:"))
        self.assertIn("max_displacement_m", run.results)
        self.assertFalse(run.failed_checks)

        summary = self.api.result(str(out), summary=True)
        self.assertEqual(summary.fields_hash, run.fields_hash)
        self.assertEqual(summary.verdict, "verified")

        checked = self.api.check(str(out))
        self.assertEqual(checked.exit_code, 0)
        self.assertEqual(checked.outcome, "pass")
        self.assertEqual(checked.fields_hash, run.fields_hash)

        report = self.api.report(str(out))
        self.assertEqual(report["status"], "ok")
        status = self.api.status(str(out))
        self.assertEqual(status["name"], "reference")

        caps = self.api.capabilities()
        self.assertIn("commands", caps)
        ver = self.api.version()
        self.assertEqual(ver["name"], "crucible")

    def test_error_cases_match_cli_contract(self):
        missing = self.tmp / "missing.json"
        with self.assertRaises(CrucibleError) as ctx:
            self.api.validate(str(missing))
        self.assertEqual(ctx.exception.exit_code, 7)
        self.assertEqual(ctx.exception.code, "io_error")

    def test_executable_resolution_prefers_env_then_bundled(self):
        old = os.environ.get("CRUCIBLE_EXE")
        try:
            os.environ["CRUCIBLE_EXE"] = "/custom/crucible"
            self.assertEqual(Crucible._resolve_executable(), "/custom/crucible")
            os.environ.pop("CRUCIBLE_EXE", None)
            resolved = Crucible._resolve_executable()
            self.assertTrue(resolved.endswith("crucible"))
        finally:
            if old is not None:
                os.environ["CRUCIBLE_EXE"] = old
            else:
                os.environ.pop("CRUCIBLE_EXE", None)

        bad = self.tmp / "bad_job.json"
        bad.write_text(
            json.dumps({"schema_version": 1, "name": "bad", "unknown_field": 1})
        )
        with self.assertRaises(CrucibleError) as ctx:
            self.api.validate(str(bad))
        self.assertEqual(ctx.exception.exit_code, 3)
        self.assertEqual(ctx.exception.code, "schema_error")
        self.assertTrue(ctx.exception.field)

        # No acceptance criteria: check exits 1 with unknown, not an exception.
        out = self.tmp / "run_no_criteria"
        job = self.write_job("no_criteria", acceptance=False, out=out)
        run = self.api.run(
            str(job), out=str(out), overwrite=True, summary=False, check=False
        )
        self.assertEqual(run.exit_code, 0)
        checked = self.api.check(str(out))
        self.assertEqual(checked.exit_code, 1)
        self.assertEqual(checked.outcome, "unknown")

        # A failed verification is surfaced through CrucibleError carrying evidence.
        fail_out = self.tmp / "run_fail"
        fail_job = self.write_job(
            "fail_verify",
            out=fail_out,
            extra={"verification": {"residual_tolerance": 1e-30}},
        )
        with self.assertRaises(CrucibleError) as ctx:
            self.api.run(str(fail_job), out=str(fail_out), overwrite=True, summary=True)
        self.assertEqual(ctx.exception.exit_code, 8)
        self.assertEqual(ctx.exception.code, "verification_failed")
        self.assertEqual(ctx.exception.payload.get("verdict"), "failed")


if __name__ == "__main__":
    unittest.main()
