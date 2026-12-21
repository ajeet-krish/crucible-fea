# Changelog

All notable changes to the CrucibleFEA product are documented here. Schema and
CLI contract versions are tracked separately in `crucible capabilities`.

## [Unreleased]

### Added
- Neutral FSI/CHT surface exchange (`fsi-cht-exchange-v1`): `docs/fsi-cht-exchange-v1.md`,
  `schema/fsi-cht-exchange-v1.schema.json`, `src/surface_exchange.hpp` IDW k-NN spatial
  mapper, `exchange_file` / `exchange_scale` / `exchange_max_distance_m` BC support
  for spatially varying `pressure`, `traction`, `temperature`, `heat_flux`,
  `surface_flux`, and `convection` (with `plan_hash` invalidation on bundle changes),
  `scripts/couple_fsi_cht.py`, and `examples/fsi_cht/` one-way FSI and CHT thermoelastic
  benchmarks.
- `sim-contract-v2` alignment: mandatory `--approve <plan_hash>` gate on `run`,
  idempotent reuse (`reused: true`), `assumptions` and `confirmations_needed` in
  `plan`, structured `error.next` recovery commands, `doctor`, `show`, `sweep`,
  `help <cmd> --json`, and `geometry`/`mesh` forwarding to external `anvil`.
- Promoted `thermoelastic`, `buckling`, `plasticity`, and `contact` analyses to
  `stable` with fail-closed verification and V&V packs (`vv-thermoelastic-v1`,
  `vv-buckling-v1`, `vv-plasticity-v1`, `vv-contact-v1`).
- Release packaging and distribution: `.github/workflows/release.yml` (macOS
  arm64, Linux x64/arm64 tarballs + SHA256SUMS, GHCR multi-arch Docker image,
  PyPI Trusted Publishing binary-bundled wheels, Homebrew tap formula),
  `packaging/install.sh`, and `scripts/agent_eval.py` Tier 1 evaluation harness.
- Iterative shift-invert subspace modal solver for large models: `solver: cg`
  forces preconditioned CG inner solves, `solver: auto` uses the direct reduced
  stiffness factor when the plan memory fits and otherwise plans the iterative
  path, and optional `modal_shift_hz` sets the shift with safe default 0.
  Iterative right-hand sides are solved concurrently with deterministic serial
  arithmetic per column; modal diagnostics expose `algorithm`, `shift_hz`,
  `inner_iterations`, `inner_converged` and `residual_history`. Iterative
  nonconvergence fails closed through verification exit 8. V&V pack
  `vv-modal-v3` documents the validated 110,565 DOF (110,271 free) T10
  5-mode balanced-profile benchmark; `scripts/benchmark_scale.py` runs it in
  the full scale suite and `--quick` skips it. Added modal shift-invert,
  shift validation, nonconvergence and direct/iterative equivalence tests.
- Optional CHOLMOD and MUMPS backend verification: `CRUCIBLE_REQUIRE_BACKENDS`
  fails configure when an enabled adapter is missing, MUMPS uses the
  sequential libraries and SPD triangular input, backend tests exercise
  available adapters against a dense reference, and a dedicated free Ubuntu CI
  job installs SuiteSparse and sequential MUMPS, builds with both adapters and
  asserts they register.
- CG warm-start support and a fail-closed positive-definiteness guard on the
  search direction (no early break on tiny scaled systems).

### Fixed
- H8 static jobs through the job contract no longer segfault in result
  postprocessing; H8 static reaches verified and unsupported H8 modal or
  thermal jobs reject cleanly at validation.
- Mesh JSON loader ignores `num_*` metadata keys written by `write_mesh_json`
  instead of treating `num_elements` as an unknown element collection.
- Thermal 2D assembly is deterministic across thread counts and repeated runs.
- Thermal 2D uses exact Dirichlet elimination instead of penalty enforcement,
  fixing load-magnitude-dependent equilibrium failures for low-flux jobs.
- Thermal 3D plans from a scalar thermal memory model instead of structural
  degrees of freedom, so default balanced selection stays on the verified
  direct path; 2D thermal explicit `solver: eigen` now uses sparse Eigen LDLT
  instead of silently running dense Cholesky.
- Plan and runtime share one solver and preconditioner policy; auto static
  above 20k DOF prefers CG with IC(0) where measured faster, and plan
  preconditioner matches the solver used.
- Iterative nonconvergence for static and thermal now returns fail-closed
  verification failure exit 8 with `verification.json` and explanation instead
  of a minimal `solver_error` exit 6 manifest.
- Convection boundary conditions require explicit `T_inf` (0 K allowed only
  when stated); static jobs with no applied load carry a `no_load` caveat.
- Modal results report real subspace iterations, convergence and solve time;
  modal verification adds `rigid_body_modes` and `subspace_convergence` checks
  and uses V&V pack `vv-modal-v2`.
- Static verification adds mandatory `reaction_balance` and `stress_sanity`
  checks and uses V&V pack `vv-static-v2`; reactions are recovered from the
  original assembled stiffness for both elimination and penalty BC modes.
- Added `crucible convergence <manifest.json>` with observed order, Richardson
  extrapolation, GCI, monotonic and oscillatory flags, acceptance criteria and
  deterministic pass, fail or unknown outcomes; schema
  `schema/convergence-v1.schema.json`.
- Gmsh loader caps declared node, element, entity and block counts and rejects
  truncated blocks; JSON file parsing caps input at 512 MB; malformed input
  tests added.
- Progress and status: deterministic JSONL progress events on stderr, atomic
  `<output_dir>.status.json` sidecar, final `status.json` in the run directory
  and `crucible status <run_dir or output_dir>`.
- Static solver diagnostics expose assembly, CSR, setup, solve-only and
  postprocess times; final peak RSS is refreshed after report rendering and
  interrupted runs carry `cancel_reason`.
- Drift provenance stores relative job and mesh paths and resolves them after
  moving a run tree with its inputs; PNG plots compress with optional zlib
  (stored fallback), reducing report HTML from about 20 MB to about 0.6 MB for
  the lug example.
- Added `scripts/measure_agent_tokens.py` reference token/byte budget probe
  and CI gate (byte budgets plus tiktoken o200k_base); added byte-budget C++
  tests.
- MCP tool responses now return a single JSON payload in `content[0].text`
  instead of duplicating it in `structuredContent`.
- Parallel deterministic COO to CSR compression by row; parallel Jacobi/block
  Jacobi apply, CG vector updates and Dirichlet elimination; thread-count hash
  equality retained.
- Optional solver backend plugin ABI with CHOLMOD and MUMPS adapters built only
  when their headers and libraries are found (`CRUCIBLE_ENABLE_CHOLMOD`,
  `CRUCIBLE_ENABLE_MUMPS` default ON); job field `solver_backend` for static
  analysis; backend license and determinism metadata in capabilities.
- Added `scripts/benchmark_scale.py` and CI scale coverage for 217k DOF T10
  and H8 static, 147k DOF thermal and 95k DOF modal max-profile; modal V&V
  scope documents the validated 56k free-DOF benchmark and budget-bound
  rejection of larger unvalidated models.
- Added `inspect <mesh> --scaffold` returning analysis options, sorted
  selectors and a validating starter job template; exposed through MCP.
- Removed mutable process globals from the solver contract path (dimension,
  DOFs per node, integration, case/plane/analysis, executable path); mesh and
  solver configuration drive all behavior, leaving the C ABI safe for
  in-process use.
- Added versioned C ABI header `src/crucible_c.h` (ABI version 1) with
  `crucible_inspect`, `crucible_validate`, `crucible_plan`, `crucible_run`,
  `crucible_result`, `crucible_cancel`, version queries and output cleanup;
  cancellation fails closed with error code `cancelled`; added deterministic
  C ABI tests and a C language smoke target in CTest.
- Added thin Python CLI wrapper package under `python/` with typed
  `RunOutcome`, `CheckOutcome` and `CrucibleError` parsing, wrapper tests in CI
  and a batch study example; no validation logic duplicated in Python.
- Added schema, loader, registry and documentation drift tests (schema
  properties and nested keys, stable analysis enum, schema file inventory,
  command/error code documentation coverage, MCP-exposed command coverage in
  SKILL.md); added `inspect_scaffold` to the agent token budget probe.

### Added
- `capabilities --all` and `--section <name>[,<name>]`; the default
  `capabilities` response is compact (about 2.1k tokens, no duplicated tool
  schemas, only callable analyses plus planned analysis ids, and V&V pack
  scope).
- `run --summary` returns a compact evidence-carrying summary (about 600
  tokens) with verdict, results, mandatory check statuses, failed check
  remedies, caveats, solver, resources, field hash, output paths and drift.
  The full result manifest remains the default and is always written to
  `result.json`.
- `result --summary` now includes compact verification checks and failed check
  details, caveats, solver, resources and acceptance outcome (about 800
  tokens) while keeping full drift detail.
- Optional job `acceptance_criteria` with source and per-metric limits;
  deterministic pass, fail or unknown evaluation stored in `result.acceptance`
  and `result.explanation.acceptance` with value, limit, margin and unit.
- `crucible check <run_dir>` evaluates acceptance from result alone and exits
  0 for pass, 1 for fail or unknown.
- Validated scope registry for `vv-static-v2`, `vv-modal-v2` and
  `vv-thermal-v1` exposed as `capabilities.vv_packs`; per-run
  `vv_manifest.json` with pack scope, check statuses, benchmark ids, field hash
  and artifact hashes.
- `crucible vv` lists packs and benchmarks; `crucible vv --run` runs built-in
  patch, modal and thermal code-verification benchmarks.
- `run --summary` and `result --summary` include compact acceptance outcome.

### Added
- Declared `units: "mm-t-s"` for static and modal analyses with explicit
  mm, tonne, s, N, MPa and t/mm3 conversion to SI; original and converted
  material and boundary values are recorded in explanation and provenance.
  Thermal requires SI; unknown, mixed or incomplete unit declarations fail
  validation.

### Changed
- Dormant headers `adaptivity.hpp`, `convergence.hpp` and `interface_3d.hpp`
  are no longer installed as public headers.
- Deterministic `fields_hash` values change for 2D thermal because of the
  deterministic assembly and elimination fix, and for auto static jobs at or
  above 20k DOF because auto now selects validated CG with IC(0).

## [1.0.0]

### Added
- Standalone product repository extracted from the Crucible-FEA case-study
  project, with CMake install, export and package configuration.
- `crucible` CLI commands: `version`, `capabilities`, `inspect`, `validate`,
  `plan`, `run`, `result`, `report`, `batch`, `mcp`, plus `list` and `bench`.
- Versioned schema v1 job and result contract with compact JSON output,
  structured errors with hints, and stable exit codes 0 to 8.
- Capability registry with command, analysis maturity (`stable`, `experimental`,
  `planned`), checks, plots, metrics, explanation sections, verdicts and
  generated MCP tool schemas.
- Fail-closed mandatory verification bundle and verdicts (`verified`,
  `usable_with_caveats`, `failed`) with exit code 8 and error code
  `verification_failed`. Thresholds are solver-owned and may only be tightened.
- Resource safety: profile budgets (`eco`, `balanced`, `max`), thread cap,
  per-job memory estimate and preflight, wall-time deadline, cancellation,
  process-per-job batch with total thread and memory admission and RSS watchdog.
- Solver fixes: linear-time IC(0) backward solve, allocation-free Block Jacobi
  apply, workspace-reusing CG, deterministic per-thread triplet assembly,
  single-pass COO to CSR conversion, and mesh JSON loader rewritten on the
  JSON DOM parser.
- Deterministic structured explanation with 15 sections covering intent, inputs,
  units, assumptions, method, results and extreme locations, verification, not
  checked, prohibited conclusions, acceptance outcome, caveats, sensitivity,
  next steps, plots and reproduction.
- Reproducibility manifest with SHA-256 job and mesh hashes, material hash,
  V&V pack id, CLI and schema versions, build id, command, resources, platform
  and deterministic engineering `fields_hash`. Drift detection in `result`,
  `report` and rendered reports.
- Built-in PNG plot set and Markdown plus self-contained HTML report rendered
  by the C++ binary with no external plotting runtime. Static 2D/3D contours,
  deformed shapes, principal stress vectors and boundary/load symbols; modal
  mode shapes with frequencies; thermal temperature contours and flux vectors.
- Generated stdio MCP wrapper with tools and input schemas sourced from the
  capability registry.
- 104 Google Test checks, four example jobs, small example mesh, resource
  baseline and lean Ubuntu/macOS CI.

### Known limitations
- Inputs are SI only in v1; declared non-SI unit conversion is planned.
- Acceptance criteria and the check command, progress events and status file,
  convergence study command and V&V artifact packs are planned P1.
- Transient dynamics, nonlinear, contact, buckling, plasticity, adaptive
  refinement and thermoelastic capabilities remain project drivers in the
  companion studies repository and are declared planned in the registry.
- No GPU or WASM solving and no in-process concurrent solves.
