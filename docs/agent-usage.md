# CrucibleFEA agent usage

CrucibleFEA exposes a versioned JSON contract so a coding agent can take a
mesh and a question to a verified result, deterministic explanation, plots,
Markdown/HTML report and concrete next steps without reading solver logs,
source code or undocumented conventions.

Everything on stdout is compact JSON. Solver logs go to `logs/solver.log` inside
the run directory. `--pretty` is for humans and costs more tokens.

## Contract at a glance (schema v1)

- Capability registry: `crucible capabilities` returns a compact registry by
  default (commands, stable analyses, planned ids, profiles, exits, error
  codes, verdicts, V&V packs). Add `--all` for the full registry including
  planned analyses and MCP tool schemas, or `--section <name>` for one section.
  `crucible version` prints the CLI version and schema version. `crucible list`
  and `crucible bench <name>` drive legacy built-in benchmark drivers and are
  not part of the job contract.
- Units: SI is the default and canonical unit system (m, kg, s, N, Pa, K,
  W/m2K). Static and modal jobs may declare `"units": "mm-t-s"` (mm, tonne, s,
  N, MPa, t/mm3); inputs are converted to SI for solving and original plus
  converted values are recorded in inputs, boundary conditions, explanation
  and reproducibility. Thermal requires SI. Unknown, mixed or incomplete
  unit declarations fail validation.
- Mesh inputs: Gmsh ASCII v4.x `.msh` (T3 in 2D, T4, H8, T10) and mesh `.json`
  (2D quads/quad8/tris, hex, tets). Any unsupported or skipped element fails
  validation for stable analyses (no silent skipping).
- Analyses callable in v1: `static`, `modal`, `thermal` (all stable).
  Dynamics, nonlinear, contact, buckling, plasticity, adaptive refinement,
  thermoelastic, step convergence, progress events, CAD meshing, material
  library, sweeps/optimization and fatigue/creep/composites are declared as
  `planned` and rejected with a `not_supported` error until promoted.
- Output: `runs/<name>/` next to the job file by default, or `output_dir`.
  Writes are staged in a hidden sibling directory and renamed atomically.
  Existing directories are never replaced unless `overwrite` is true or
  `--overwrite` is passed.

## Workflow for an agent

1. Learn the tool in one small call:

   ```sh
   build/crucible capabilities
   ```

2. Inspect a mesh before writing a job:

   ```sh
   build/crucible inspect path/to/mesh.msh
   ```

   The reply lists nodes, elements by type, DOFs, bounding box, physical sets
   with counts, and any skipped/unsupported elements. Add `--scaffold` to
   include `analysis_options`, sorted `selectors` and a `job_template` using
   discovered sets (or explicit extreme nodes when the mesh has no sets); the
   template validates as-is for the default `static` analysis and is a
   starting point for material, loads and alternate analyses.

3. Write a job JSON next to the mesh (or reference it relatively), then:

   ```sh
   build/crucible validate my_job.json
   build/crucible plan my_job.json
   build/crucible run my_job.json --approve <plan_hash> --summary
   build/crucible result runs/<name> --summary
   build/crucible show runs/<name> --summary
   build/crucible check runs/<name>
   build/crucible report runs/<name>
   ```

   Additional `sim-contract-v2` commands: `crucible doctor`,
   `crucible help <command> --json`, `crucible sweep <manifest.json>`,
   `crucible export-surface <run_dir> [--set <name>] --out <bundle_dir>`,
   `crucible geometry inspect <file>`, and `crucible mesh generate <spec.json>`
   (delegating CAD/mesh operations to the external `anvil` CLI).

   `capabilities` is compact by default and about 2.1k tokens; add
   `--all` for the full registry including tool schemas, or
   `--section <name>[,<name>]` for one or more top-level sections.
   `plan` returns estimated peak memory, recommended solver and
   `budget.verdict`. `run` writes `result.json`, `verification.json`,
   `report.md`, `report.html`, plots, field files and logs. Without flags,
   `run` prints the full result manifest unchanged; `run --summary` prints the
   compact evidence summary (verdict, results, check ids and statuses, failed
   check remedies, caveats, solver, resources, field hash, output paths and
   drift). `report` re-renders Markdown and self-contained HTML from
   `result.json` and plot files alone.

## Minimal job

```json
{
  "schema_version": 1,
  "name": "bracket_static",
  "mesh": "bracket.mesh.msh",
  "units": "SI",
  "analysis": "static",
  "material": { "E": 7.17e10, "nu": 0.33, "rho": 2810, "thickness": 0.016 },
  "boundary_conditions": [
    { "type": "constraint", "set": "fixed_base" },
    { "type": "force", "set": "pin_bore", "components": [0, -1000, 0] }
  ],
  "resources": { "profile": "balanced" }
}
```

Unknown properties are schema errors. Full field list:
`schema/job-v1.schema.json`.

## Boundary conditions

Selectors: exactly one of `set` (physical group name), `nodes` (explicit 0-based
node indices), or `"all": true`.

| type | analysis | fields | notes |
|---|---|---|---|
| `constraint` | static, modal | `dofs` optional, `value` default 0 | Dirichlet displacement |
| `force` | static | `components` array, length = mesh dimension | Nodal force in N per node |
| `pressure` | static | `value` Pa | 3D triangular surface set, inward normal |
| `traction` | static | `value` as 3-entry vector Pa | 3D triangular surface set |
| `temperature` | thermal | `value` K | Dirichlet temperature |
| `heat_flux` | thermal 2D | `value` W per node | Nodal heat flux |
| `surface_flux` | thermal 3D | `value` W/m2 (or `exchange_file`) | 3D surface set, positive into domain |
| `convection` | thermal 3D | `h` W/m2K, `T_inf` K required (or `exchange_file`) | 3D surface set; `T_inf` must be stated, including explicit 0 K |

Mechanical (`pressure`, `traction`) and thermal (`temperature`, `heat_flux`,
`surface_flux`, `convection`) boundary conditions also support
`exchange_file` (path to an `fsi-cht-exchange-v1` bundle directory or
`manifest.json`), optional `exchange_scale` (default `1.0`), and
`exchange_max_distance_m` (default `0.05` m). See
`docs/fsi-cht-exchange-v1.md` and `scripts/couple_fsi_cht.py`.

Modal jobs accept constraints only. 2D meshes support `force` only for loads.
`volume_materials` maps Gmsh volume set names to material overrides (T10 only).
A model with no free DOFs (all DOFs constrained, or all nodes fixed in
temperature) is rejected at validation.

## Modal solver and shift-invert

Modal analysis uses shift-invert subspace iteration. `solver: auto` selects the
direct reduced-stiffness factor when its estimated memory fits the job budget,
otherwise the iterative path; `solver: eigen` or `cholesky` requests direct,
and `solver: cg` requests iterative shift-invert with preconditioned CG inner
solves. Plan reports `solver.algorithm` (`direct_shift_invert_subspace` or
`iterative_shift_invert_subspace`), the preconditioner and the shift.
Optional `modal_shift_hz` (default 0, finite and non-negative) applies the
spectral shift `sigma = (2*pi*modal_shift_hz)^2` to `K_ff - sigma M_ff`; keep a
positive shift below the lowest natural frequency so the shifted operator
remains positive definite for CG. Modal results expose `iterations` (outer
subspace iterations), `inner_iterations`, `inner_converged`, `converged`,
`algorithm`, `shift_hz`, `solve_time_ms` and `residual_history`. Iterative
inner nonconvergence is fail-closed: verification fails `subspace_convergence`
and/or `eigen_residual`, exits 8 with `verification_failed`, and never claims a
verified result. `vv-modal-v3` documents the validated benchmark at 110,565
total DOF (110,271 free) T10 5-mode cantilever under the balanced profile with
iterative shift-invert IC(0) CG.

## Verification, verdicts and fail-closed rules

Every callable result carries a verification bundle from
`verification.json` and `result.json.verification`. Mandatory checks are
solver-owned and cannot be disabled or loosened.

| analysis | mandatory checks |
|---|---|
| static | `boundary_resolution`, `mesh_validity`, `finite_values`, `linear_residual`, `equilibrium`, `reaction_balance`, `energy_balance`, `stress_sanity`, `solver_convergence` |
| modal | `boundary_resolution`, `mesh_validity`, `finite_values`, `mode_count`, `rigid_body_modes`, `subspace_convergence`, `eigen_residual` |
| thermal | `boundary_resolution`, `mesh_validity`, `finite_values`, `linear_residual`, `energy_balance`, `solver_convergence` |

Each check has id, plain-language description, definition (metric,
normalization and practical meaning), metric, value, threshold, comparison,
status, consequence of failure, remedy and evidence file.

Verdict vocabulary:

- `verified`: all mandatory checks passed and no caveats apply.
- `usable_with_caveats`: all mandatory checks passed; a named caveat applies
  with its cause and remedy (for example low-quality elements, slower iterative
  convergence, or `no_load` when a static job applies no load).
- `failed`: a mandatory check failed or could not be evaluated. `run` returns
  status error, error code `verification_failed`, exit code `8`, writes
  `result.json` labelled failed with no field outputs and no plots, and the
  report is labelled failed. No verified claim is permitted. Iterative solver
  nonconvergence is reported through the failed `solver_convergence` or
  `subspace_convergence` check with this same exit code and verification
  bundle, not as a generic `solver_error`.

Thresholds are printed in every check. A job may tighten them through
`verification: { residual_tolerance, equilibrium_tolerance, energy_tolerance }`
(static/thermal; modal accepts only `residual_tolerance` for the eigenproblem
residual). A value above the solver default is rejected at validation. Effective
overrides are echoed in `verification.threshold_overrides`.

## Explanation contract

`result.json.explanation` is generated deterministically from run facts and
contains all sections needed to answer: intent; inputs (original and SI units,
source); units; assumptions; method and execution; results with units and
extreme-value locations; verification with residual definitions and check
values; not checked; prohibited conclusions; acceptance outcome (descriptive
when no criteria are supplied); caveats; sensitivity untested; next steps
(action, reason, executable command or request, expected outcome); plots; and
reproduction.

The explanation never implies adequacy. Without acceptance criteria the
acceptance section is explicitly `descriptive` and outcome `unknown`; with
criteria it carries the deterministic pass, fail or unknown outcome and
per-criterion margins.

## Plots and report

`run` renders the standard plot set with the built-in C++ rasteriser (no Python
or external plotting runtime) and writes PNG files under `plots/` plus a
captions/manifest block in `result.json.plots`. Each plot carries title, units,
min/max, deformation scale factor, source field and run name both on the image
and in the manifest.

- static: mesh view, deformed shape with undeformed outline, von Mises and
  stress component contours, principal stress vectors, boundary and load
  symbols. 3D meshes use a fixed isometric projection of boundary faces.
- modal: mesh view, boundary conditions, mode shapes with frequencies.
- thermal: mesh view, temperature contour, heat flux vectors, thermal boundary
  conditions.

`result.json.plots.recommended` lists plots that were not generated with a
reason and data file (for example convergence study when no mesh family exists,
or verification history when no iteration history was recorded).

`crucible report <run_dir>` renders `report.md` and self-contained
`report.html` (PNG embedded as base64) from `result.json` and plot files alone.
Missing optional artifacts are listed in `missing_artifacts` and marked in the
report; the report never invents content. A failed run report is clearly
labelled failed and contains no unlabelled valid-looking plots.

## Reproducibility, determinism and drift

`result.json.reproducibility` records SHA-256 of the job and mesh files,
material definition hash, V&V pack id, CLI and schema versions, build id,
command, resources, platform, seeds (not applicable for deterministic linear
solves) and a deterministic `fields_hash` over the engineering field values
(IEEE-754 little-endian doubles; timings, PIDs and timestamps excluded). The
same job, mesh, build and platform reproduce identical engineering values and
an identical `fields_hash`.

When a mesh or job file no longer matches the manifest hash, the job or mesh
file is missing, or a result schema version is incompatible, `result`, `report`
and rendered reports flag drift instead of presenting a stale result as current.
Readers fail explicitly on unsupported result schema versions.

## Resources and safety

| profile | threads (10-thread Mac) | memory | default timeout |
|---|---|---|---|
| `eco` | 2 | 2048 MB | 300 s |
| `balanced` | 5 | 4096 MB | 600 s |
| `max` | 8 | 8192 MB | 1200 s |

Threads are capped to the hardware thread count. `plan` and `run` reject jobs
whose estimated peak memory exceeds the job budget before allocating. Use
`resources.force: true` or `--force-budget` only for an intentional overrun.
The runtime enforces the wall deadline and memory budget during CG iterations
and checks cancellations. Ctrl-C stops a solve with exit code 5; a crashed or
cancelled run never publishes a partial output directory (staging is atomic).

CLI overrides for `validate`, `plan` and `run`: `--profile`, `--threads`,
`--memory-mb`, `--timeout-s`, `--out DIR`, `--overwrite`, `--force-budget`,
`--experimental`.

## Batch runs

`crucible batch manifest.json` runs one child process per job, caps the sum of
running worker threads and estimated memory, lowers child priority, samples
child RSS every 100 ms and terminates children over budget or timeout.

```json
{
  "schema_version": 1,
  "resources": { "profile": "balanced", "threads": 5, "memory_mb": 8192 },
  "jobs": [
    { "job": "jobs/a.json", "output_dir": "../output/a" },
    { "job": "jobs/b.json", "output_dir": "../output/b" }
  ]
}
```

Stdout is JSON lines: `job_started`, `job_finished`, then one `batch_finished`
summary line listing every job outcome. A failing job does not stop the others.
Exit code is 0 only when all jobs succeed.

## MCP wrapper

`crucible mcp` starts a stdio JSON-RPC MCP server over the same contract. Tool
names, descriptions and input schemas are generated from the capability
registry at runtime; nothing is hand-maintained. MCP exposes `version`,
`capabilities`, `inspect`, `validate`, `plan`, `run`, `result` and `report`.
`check`, `convergence`, `status`, `vv` and `batch` are CLI-first and not
exposed through MCP.

Each tool call returns one compact JSON payload in `content[].text`;
`structuredContent` is intentionally omitted now to avoid sending every
payload twice. Nonzero command exits set `isError: true`; errors keep the CLI
structured shape (`status`, `error.code`, `error.message`, `error.field`,
`error.hint`). Bad arguments or unexpected exceptions never crash the server.
`run` blocks until completion (or until the client cancels by closing stdin or
killing the server) and accepts `summary: true` for the compact evidence
summary. The wrapper runs the contract in-process, so no child process is
orphaned; output publishing is atomic, so cancellation leaves no partially
published output directory, though a forced kill may leave a hidden temporary
sibling.

## Exit codes

| code | meaning |
|---|---|
| 0 | ok |
| 1 | batch completed with failed jobs, or `check` outcome not pass (fail or unknown) |
| 2 | CLI usage error |
| 3 | schema or JSON syntax error, unsupported result schema |
| 4 | validation error (unknown set, unsupported element, planned analysis, loosened threshold, bad job semantics) |
| 5 | resource error (memory budget, timeout, cancelled) |
| 6 | solver error (singular matrix, factorization failure, invalid solver state) |
| 7 | IO error (missing file, output exists) |
| 8 | verification failed: mandatory check failed; no verified claim |

Error codes are listed by `capabilities.error_codes`: `usage_error`,
`schema_error`, `validation_error`, `resource_error`, `verification_failed`,
`solver_error`, `io_error`, `output_exists`, `mesh_error`, `internal_error`,
`not_supported`, `cancelled`, `timeout`, `memory_budget_exceeded`,
`drift_detected`, `approval_required`, `approval_mismatch`, `dependency_missing`.

Errors are `{"status":"error","error":{"code","message","field","hint","exit_code","next":[{"cmd","why"}]}}`.
The `hint` names the next action, for example available physical sets, valid
bounds for a field, or the remedy for a failed check.

## Reading results

`crucible result <run_dir> --summary` returns status, verdict, maturity, V&V
pack, key engineering results, error (if any), `fields_hash`, solver and
resources summary, compact verification checks (all check ids and statuses,
failed check details with remedies, caveats, threshold overrides) and the
drift object, without loading plots or explanation text. `crucible run
--summary` returns the same evidence summary plus `output_dir` and `outputs`
artifacts; the full manifest remains in `result.json`.

`result.json` keys for engineering values always carry SI units in their
names: `max_displacement_m`, `max_von_mises_pa`, `min_temperature_k`,
`max_temperature_k`, `frequencies_hz`. Results are always reported in SI even
when the job declared `mm-t-s`. `results.extremes` records the node or element
id and model coordinates (SI) of each extreme value. Field files listed in
`outputs` and plots in `plots.generated` are relative to the run directory.
`logs/solver.log` holds solver console output.

## Declared units

`units` may be `SI` (default) or `mm-t-s` for static and modal analyses.
`mm-t-s` uses mm for mesh coordinates, displacements and thickness; tonne for
mass so density is t/mm3; seconds for time; N for force; MPa for E, pressure
and traction. Conversion to SI uses length 0.001 m, force 1 N, stress 1e6 Pa
and density 1e12 kg/m3; forces are numerically unchanged. For `mm-t-s`,
`material` must explicitly contain `E`, `nu`, `rho` and `thickness` so no SI
default can be silently mixed; volume material overrides follow the same rule.
Thermal analysis requires SI and rejects `mm-t-s`. `inspect <mesh>` reports
coordinates as stored in the mesh file; conversion to SI happens for jobs that
declare `mm-t-s`. Provenance records the declared system, factors, original
material values, original converted boundary values and converted SI material
values.

## Acceptance criteria and check

A job may include optional `acceptance_criteria` with a `source` label and a
non-empty `limits` array. Each limit has `metric`, `op` (`<=`, `>=`, `<`, `>`)
and `value`, with an optional `id`. Supported metrics are analysis specific:
`max_displacement_m` and `max_von_mises_pa` for static; `min_frequency_hz` and
`max_frequency_hz` for modal; `min_temperature_k` and `max_temperature_k` for
thermal.

`run` evaluates criteria deterministically and stores the result in
`result.json.acceptance` and `result.json.explanation.acceptance`. Outcome is
`pass` only when verification is verified and every limit is satisfied,
`fail` when verification is verified and a limit is not satisfied, and
`unknown` when no criteria were supplied, verification failed, or a referenced
metric is missing. Each criterion records its value, limit, margin, unit and
satisfied flag.

`crucible check <run_dir>` evaluates and prints the stored deterministic
outcome from `result.json` alone: `status`, `outcome`, `acceptance`, verdict,
`fields_hash` and `run_dir`. Exit code is 0 for `pass`, 1 for `fail` or
`unknown`. Every run also writes `vv_manifest.json` with the pack id, pack
scope, check statuses, benchmark ids, `fields_hash` and SHA-256 hashes of key
artifacts.

## Progress and status

`run` writes deterministic JSONL progress events to stderr (`run_started`,
phase transitions and `run_finished`, with sequence, name, analysis, phase and
outcome; no timestamps or PIDs). Live status is atomically updated at the
sidecar `<output_dir>.status.json`; on completion the same final status is
written as `<run_dir>/status.json` and listed in `outputs`. `crucible status
<run_dir or output_dir>` prints the status JSON, preferring the published run
status and falling back to the live sidecar. Static solver results now include
`assembly_time_ms`, `csr_time_ms`, `setup_time_ms`, `solve_only_time_ms` and
`postprocess_time_ms`; `resources.peak_rss_mb` is refreshed after report
rendering; cancelled or timed-out runs carry `cancel_reason` in the failed
result. Drift provenance also stores `job_file_relative` and
`mesh_file_relative`, so moving a run tree with its inputs together resolves
provenance without false drift. PNG plots use optional zlib compression when
available at build time, with a std-only stored-block fallback.

`crucible vv` lists validated scope packs and benchmark metadata;
`crucible vv --run` runs the built-in code-verification benchmarks (patch
test, linear thermal gradient, slender cantilever modal frequency, reaction
balance and synthetic GCI recovery) and returns 0 only when all pass.

## Convergence study and GCI

`crucible convergence <manifest.json>` runs a mesh-refinement study over at
least three contract jobs and evaluates observed order, Richardson
extrapolation and the grid convergence index. Manifest schema
`schema/convergence-v1.schema.json`:

```json
{
  "schema_version": 1,
  "name": "tip_study",
  "metric": "max_displacement_m",
  "safety_factor": 1.25,
  "acceptance": {
    "source": "mesh independence policy",
    "max_gci_relative": 0.05,
    "min_observed_order": 1.5,
    "max_relative_change": 0.05
  },
  "levels": [
    {"job": "coarse.json", "h": 0.25},
    {"job": "medium.json", "h": 0.125},
    {"job": "fine.json", "h": 0.0625}
  ]
}
```

Levels may be listed in any order; they are sorted by `h` from coarse to fine
and duplicates are rejected. Each job is run through the normal contract into
`convergence_runs/<name>/level_<i>`; relative job paths resolve from the
manifest directory. The metric must be one of the supported scalar result
metrics. Non-monotonic or indeterminate series, failed levels or invalid GCI
yield outcome `unknown`, never a pass. Without acceptance criteria the computed
GCI is reported with outcome `unknown` as descriptive. With criteria outcome is
`pass` only when the series is valid and every criterion is satisfied; exit
code is 0 for pass and 1 for fail or unknown. Output includes observed order,
refinement ratios, Richardson value, relative and absolute GCI, relative fine
change, monotonic and oscillatory flags, level results and criteria margins.

## C ABI and Python wrapper

`src/crucible_c.h` declares ABI version 1 (`CRUCIBLE_ABI_VERSION`) with
synchronous functions `crucible_inspect`, `crucible_validate`,
`crucible_plan`, `crucible_run`, `crucible_result`, `crucible_cancel`,
`crucible_abi_version`, `crucible_version` and `crucible_output_free`. Each
call runs the same in-process CLI contract and returns the compact JSON text
and exit code; this layer adds no validation rules. Calls in one process are
serialized because stdout is captured while a call runs. `crucible_cancel`
requests cancellation of the active C ABI run and the run fails closed with
error code `cancelled` and no partially published output. The header is
installed with the library; link `crucible_fea` and include `crucible_c.h`.

The thin Python package under `python/` (install with `pip install ./python`)
wraps the CLI executable directly with standard-library subprocess calls and
typed parsing (`Crucible`, `RunOutcome`, `CheckOutcome`, `CrucibleError`).
Set `CRUCIBLE_EXE` or pass `executable=` when `crucible` is not on `PATH`.
The wrapper forwards arguments and parses exit codes and JSON without adding
validation rules; `run` defaults to the CLI default output and accepts
`summary=True`; `check` returns the pass/fail/unknown outcome for exit 0 or 1.
Run the wrapper tests with
`CRUCIBLE_EXE=$PWD/build/crucible python3 -m unittest discover -s python/tests -v`
and see `python/examples/batch_study.py` for a batch study example.

## Current limits

- Static and modal accept SI or mm-t-s; thermal accepts SI only.
- 2D thermal is Q4 only; 3D thermal is T10 only; modal is Q4/T4/T10 only.
- Unsupported Gmsh element types are reported and fail validation.
- `pressure`/`traction` need triangular boundary faces from T4/T10 meshes.
- Optional solver backend plugins: set `solver_backend` to `builtin` (default),
  `cholmod` or `mumps` for static analysis when the corresponding external
  library was found at build time (`CRUCIBLE_ENABLE_CHOLMOD` and
  `CRUCIBLE_ENABLE_MUMPS` default ON; `CRUCIBLE_REQUIRE_BACKENDS=ON` fails
  configure unless every enabled backend is found). Plugins are not bundled;
  their license and determinism class appear in
  `capabilities.backends.solver_plugins`. Plan memory for plugin backends uses
  the direct-factor estimate. A dedicated Ubuntu CI job installs SuiteSparse
  and sequential MUMPS and asserts both plugins register and pass tests.
- Modal jobs use direct or iterative shift-invert subspace iteration. The
  validated scope is `vv-modal-v3` up to the 110,565 DOF T10 benchmark under
  the balanced profile; larger models require plan budget approval and remain
  under a separate V&V decision.
- Artifact archive packaging and additional unit systems are planned P1.
- Dormant headers `adaptivity.hpp`, `convergence.hpp` and `interface_3d.hpp`
  remain internal source notes and are not installed as public headers; the
  active convergence calculation lives in `src/convergence_analysis.hpp`.
- Progress events are phase-level; direct factorization runs without internal
  interrupt callbacks and is checked between phases.
- C ABI calls are serialized per process because stdout is captured; use
  batch or separate processes for concurrent runs. There is no GPU compute or
  WASM target.
