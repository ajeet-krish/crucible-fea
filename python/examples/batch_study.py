#!/usr/bin/env python3
"""Example batch study using the thin CrucibleFEA Python CLI wrapper.

Usage:
  python3 python/examples/batch_study.py [mesh.msh]
"""

import json
from pathlib import Path
import sys
import tempfile

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "python"))

from crucible_fea import Crucible, CrucibleError  # noqa: E402


def main() -> int:
    mesh = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else REPO / "examples" / "meshes" / "lug_bracket.msh"
    )
    api = Crucible()
    load_scales = [0.5, 1.0, 2.0]
    rows = []
    with tempfile.TemporaryDirectory(prefix="crucible_batch_") as tmp:
        tmp_path = Path(tmp)
        for scale in load_scales:
            name = f"lug_f{scale:.1f}".replace(".", "p")
            job_path = tmp_path / f"{name}.json"
            out = tmp_path / "runs" / name
            job = {
                "schema_version": 1,
                "name": name,
                "mesh": str(mesh.resolve()),
                "units": "SI",
                "analysis": "static",
                "material": {
                    "E": 7.17e10,
                    "nu": 0.33,
                    "rho": 2810.0,
                    "thickness": 0.016,
                },
                "boundary_conditions": [
                    {"type": "constraint", "set": "fixed_base"},
                    {"type": "force", "set": "pin_bore", "components": [0, -1000.0 * scale, 0]},
                ],
                "resources": {"profile": "balanced"},
                "vtk": False,
            }
            job_path.write_text(json.dumps(job, indent=2))
            try:
                outcome = api.run(
                    str(job_path), out=str(out), overwrite=True, summary=True
                )
                rows.append(
                    (name, outcome.verdict, outcome.results.get("max_displacement_m"))
                )
            except CrucibleError as exc:
                rows.append((name, f"error:{exc.code}", None))
    for name, verdict, disp in rows:
        value = f"{disp:.6e}" if isinstance(disp, (int, float)) else "n/a"
        print(f"{name:16s} {verdict:18s} max_displacement_m={value}")
    return 0 if all(v == "verified" for _, v, _ in rows) else 1


if __name__ == "__main__":
    sys.exit(main())
