---
name: crucible-fea
description: Run bounded, verified finite element simulations with the CrucibleFEA CLI or its generated MCP wrapper. Use for static, modal or thermal analysis on Gmsh .msh or 2D mesh JSON, including batch runs under CPU and memory budgets, reports, plots and provenance checks.
---

# CrucibleFEA

Use `build/crucible` (or `crucible mcp` for the same contract as MCP tools).
Do not call solver drivers directly.

## Contract essentials

- Inputs default to SI. Static and modal jobs may declare
  `"units": "mm-t-s"` (mm, tonne, s, N, MPa, t/mm3) with explicit `E`, `nu`,
  `rho` and `thickness`; outputs remain SI. Thermal requires SI. Unknown,
  mixed or incomplete unit declarations are rejected.
- `crucible version` prints CLI and schema versions; `inspect <mesh> --scaffold`
  adds a validating starter `job_template`, sorted selectors and analysis
  options so a first job needs no guessed field or set name.
- Workflow: `capabilities` -> `inspect <mesh>` -> write `job.json` ->
  `validate` -> `plan` -> `run <job> --approve <plan_hash> --summary` -> optional
  `result <run_dir> --summary` -> `report <run_dir>`. `run --summary` prints a
  compact evidence summary; the full manifest is always in `result.json`.
- Every contract command prints compact JSON. Add `--pretty` only for humans.
  `capabilities` is compact by default; use `--all` or `--section <name>` for
  the full registry or one section.
- Solver logs go to `<run_dir>/logs/solver.log`, never stdout.
- `run` refuses to overwrite unless `overwrite: true` or `--overwrite`.
- Default jobs use the balanced profile: half the hardware threads, 4096 MB,
  600 s. Keep defaults unless the user asks otherwise.
- Callable analyses are stable: `static`, `modal`, `thermal`, `thermoelastic`, `buckling`, `plasticity`, `contact`, `nonlinear`. Other families are
  declared `planned` in `capabilities` and rejected with `not_supported`.
- Modal jobs use direct or iterative shift-invert subspace iteration; `solver:
  cg` forces iterative preconditioned CG, `modal_shift_hz` is optional (default
  0, keep positive shifts below the first natural frequency), and results
  report algorithm, outer/inner iterations, convergence and residual history.
  Validated scope is `vv-modal-v3` through the 110k DOF T10 benchmark.

## Fast path

```sh
build/crucible version
build/crucible capabilities
build/crucible inspect path/to/mesh.msh [--scaffold]
build/crucible validate path/to/job.json
build/crucible plan path/to/job.json
build/crucible run path/to/job.json --summary
build/crucible result path/to/runs/<name> --summary
build/crucible report path/to/runs/<name>
```

`run` writes `result.json`, `verification.json`, `report.md`, self-contained
`report.html`, standard PNG plots under `plots/` and logs. Every result has a
verdict: `verified`, `usable_with_caveats` or `failed`. Check the verdict and
caveats before relaying any number; read `result.json.verification.checks` for
the evidence and `result.json.explanation` for the deterministic account.

A `failed` verdict returns exit code 8 with error code `verification_failed`,
writes a result clearly labelled failed, produces no plots and must never be
reported as a verified answer. Tightening verification thresholds is allowed;
loosening solver-owned thresholds is rejected.

Optional job `acceptance_criteria` (source plus limits on result metrics) are
evaluated into `result.acceptance` with outcome `pass`, `fail` or `unknown`
and margins. `crucible check <run_dir>` prints the deterministic acceptance
outcome (exit 0 for pass, 1 for fail or unknown). Without criteria the outcome
is `unknown` and descriptive. `crucible vv` lists validated scope packs and
benchmarks; `crucible vv --run` runs built-in V&V benchmarks. `crucible
convergence <manifest.json>` runs a GCI study over at least three job levels
and returns pass, fail or unknown. Each run writes `vv_manifest.json` with pack
scope, check statuses and artifact hashes. `run` emits progress JSONL on
stderr and writes status sidecars; `crucible status <run_dir or output_dir>`
reads current or final status.

## Boundary conditions

Selectors use physical group names listed by `inspect`, explicit `nodes`, or
`"all": true`. 3D T10 pressure and traction use triangular surface sets. 2D
meshes use `force`; thermal uses `temperature`, `heat_flux` (2D),
`surface_flux` and `convection` (3D, `T_inf` required). Mechanical and thermal
surface BCs also accept `exchange_file` (with optional `exchange_scale` and
`exchange_max_distance_m`) pointing to an `fsi-cht-exchange-v1` bundle (see
`docs/fsi-cht-exchange-v1.md` and `scripts/couple_fsi_cht.py`). Report and result state `maturity`,
`vv_pack` and `fields_hash`; keep the run directory with `result.json` and
`report.html` as the deliverable.

## Batch and MCP

```sh
build/crucible batch manifest.json
build/crucible mcp
```

`batch` caps total running threads and estimated memory and emits JSONL events
plus a final summary. A failing job does not stop the rest.

`crucible mcp` serves JSON-RPC over stdio; tools and schemas come from the
capability registry. Calls return one compact JSON payload in
`content[].text`; `structuredContent` is omitted to avoid duplicate tokens.
`run` blocks and accepts summary=true for the concise evidence summary;
cancellation is by closing stdin or killing the server (no orphan child, no
partial published output).

## Errors

| exit | code | action |
|---|---|---|
| 2 | `usage_error` | fix arguments |
| 3 | `schema_error` | fix JSON syntax, unknown keys or wrong types |
| 4 | `validation_error` or `not_supported` | use the hint: available sets, supported elements, analysis limits, threshold bounds |
| 5 | `resource_error` | lower mesh size, use `cg`/`ic0`, raise budget, or set `force` only if intentional |
| 6 | `solver_error` | check constraints, material, mesh quality or singular matrix |
| 7 | `io_error` or `output_exists` | fix paths or choose a new output directory |
| 8 | `verification_failed` | mandatory check failed, including iterative nonconvergence; read `verification.checks` remedies and `result_json`; do not claim a verified result |

If the job or mesh changed after the run, `result` and `report` flag drift
instead of presenting a stale result as current.

Do not guess set names or fields; `capabilities`, `schema/job-v1.schema.json`
and `docs/agent-usage.md` are authoritative.
