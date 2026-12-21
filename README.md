# CrucibleFEA

CrucibleFEA is a C++20 finite element solver, command line tool and agent-facing
simulation contract for linear static, modal and steady-state thermal analysis
on 2D and 3D meshes. It is built to be safe on a single laptop, verifiable by
default and easy for both engineers and coding agents to drive.

Case studies, CAD models and the interactive portfolio live in the companion
repository: https://github.com/ajeet-krish/FEA-studies

## What makes it different

- Bounded by default. Every run has a thread cap, memory budget and wall-time
  deadline. Jobs are cost-estimated before large allocations. Defaults leave
  headroom for the operating system (balanced profile uses half the hardware
  threads, 4096 MB and 600 s).
- Fail-closed verification. Mandatory checks for boundary resolution, mesh
  validity, finite values, linear residual, equilibrium, energy balance and
  solver convergence produce a verdict of `verified`, `usable_with_caveats` or
  `failed`. A failed mandatory check exits with code 8, returns error code
  `verification_failed` and no verified claim.
- Deterministic, reproducible output. Each run writes a structured explanation,
  a SHA-256 reproducibility manifest, a deterministic engineering `fields_hash`,
  captioned PNG plots and Markdown plus self-contained HTML reports. The report
  command re-renders from `result.json` and plot files alone and flags drift when
  the job or mesh changes.
- Auditable acceptance and V&V. Optional job acceptance criteria evaluate
  deterministically to pass, fail or unknown with margins; `crucible check`
  reports the outcome; every run writes `vv_manifest.json` with validated
  scope, checks and artifact hashes; `crucible vv --run` executes built-in
  patch, modal and thermal code-verification benchmarks.
- Agent-ready contract. A versioned JSON job and result schema, compact JSON
  output, stable exit and error codes, compact capabilities, evidence-carrying
  result and run summaries and a generated MCP stdio wrapper expose the same
  contract to people, scripts and agents.
- No external plotting runtime. Plots and reports are rendered by the C++ binary
  with a built-in rasteriser and PNG writer; zlib compression is used when
  available at build time with a std-only stored fallback.
- Progress and status. `run` emits deterministic progress JSONL on stderr and
  writes atomic status sidecars and `status.json`; `crucible status` reads them.

## Analyses and element support

- Static structural analysis: 2D bar, T3, Q4, Q8; 3D T4, H8, T10 quadratic
  tetrahedra. Linear elastic isotropic materials, plane stress or plane strain,
  selective reduced integration and B-bar locking mitigation, consistent surface
  pressure and traction, body forces, penalty tie constraints, multi-material
  T10 volume sets.
- Modal analysis: natural frequencies and mode shapes on Q4, T4 and T10 models
  with consistent mass and shift-invert subspace iteration. A direct reduced
  stiffness factor is used when the plan budget fits; larger models and
  `solver: cg` use deterministic preconditioned CG inner solves, with optional
  `modal_shift_hz`. Modal diagnostics expose outer and inner iterations,
  algorithm, shift, residual history and convergence.
- Steady-state thermal analysis: 2D Q4 and 3D T10 conduction with nodal and
  surface heat flux, convection and heat generation.
- Solver backends: optional Eigen sparse LDLT direct backend, dense Cholesky,
  preconditioned CG with Jacobi, SSOR, IC(0) and Block Jacobi, plus an optional
  plugin boundary for external CHOLMOD and MUMPS direct libraries when found at
  build time (never bundled; exercised by a dedicated Ubuntu CI job). Parallel deterministic CSR compression and
  vector, Jacobi and block-Jacobi updates preserve thread-count hash equality.
  Grid size memory is estimated with `plan` before solving.
- Meshes: Gmsh ASCII v4.x `.msh` and mesh `.json`. Unsupported or skipped
  elements are reported and fail validation for stable analyses.
- Units: SI is canonical and default. Static and modal jobs may declare
  `mm-t-s` (mm, tonne, s, N, MPa, t/mm3); inputs are converted to SI and both
  original and converted values are recorded in provenance. Thermal requires SI.

The capability registry is the authoritative list. Run `crucible capabilities`.

## Installation

Prebuilt binaries and packages are published on version tags:

- **Homebrew (macOS Apple Silicon & Linux):**
  ```sh
  brew install ajeet-krish/tap/crucible-fea
  ```
- **PyPI (binary-bundled wheel, zero compiler required):**
  ```sh
  pip install crucible-fea
  ```
- **Shell installer (GitHub Releases with SHA-256 verification):**
  ```sh
  curl -fsSL https://raw.githubusercontent.com/ajeet-krish/crucible-fea/main/packaging/install.sh | sh
  ```
- **Container (GHCR with `crucible` + `gmsh`):**
  ```sh
  docker run --rm ghcr.io/ajeet-krish/crucible-fea:latest doctor
  ```

For STEP CAD-to-mesh automation, install [anvil-mesh](https://github.com/ajeet-krish/anvil-mesh) and `gmsh`.

## Build

Requirements: CMake 3.15+, a C++20 compiler, OpenMP. Eigen3 is optional but
recommended for the sparse direct solver. Google Test is fetched by CMake for
the test suite.

```sh
cmake -B build
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

On Apple Silicon with Homebrew, CMake discovers `/opt/homebrew/opt/libomp`
automatically. On Ubuntu install `libomp-dev` and `libeigen3-dev`; on macOS run
`brew install libomp eigen`.

Install and export the library and CLI:

```sh
cmake --install build --prefix "$HOME/.local"
```

Consumers can use `find_package(crucible-fea CONFIG REQUIRED)` and link
`crucible-fea::crucible_fea`, or fetch a tagged release with CMake FetchContent.

## Quick start

```sh
# Discover commands, analyses, maturity, exit codes and tool schemas
# Compact by default; use --all or --section <name> for the full registry
./build/crucible capabilities

# Inspect a mesh: nodes, DOFs, bounds, element types, physical sets
./build/crucible inspect examples/meshes/lug_bracket.msh

# Validate, cost-plan, run, read the verdict and render the report
# run --summary prints a compact evidence summary; omit it for the full manifest
./build/crucible validate examples/jobs/lug_static.json
./build/crucible plan examples/jobs/lug_static.json
./build/crucible run examples/jobs/lug_static.json --summary
./build/crucible result examples/jobs/runs/lug_static --summary
./build/crucible report examples/jobs/runs/lug_static

# Process-per-job batch under shared thread and memory budgets
./build/crucible batch examples/batch_lug_manifest.json

# Generated MCP stdio wrapper (tools and schemas come from the registry)
./build/crucible mcp
```

Example jobs cover static, modal, thermal and preconditioned CG runs on a small
T10 lug bracket mesh. Outputs are staged in a hidden sibling directory and
published atomically. Existing run directories are never overwritten without
`overwrite: true` or `--overwrite`. Solver logs go to `logs/solver.log`; stdout
is compact JSON.

## Verification and verdicts

Every run writes `verification.json` and `result.json.verification`. Mandatory
checks are solver-owned and cannot be disabled or loosened. A job may tighten
thresholds for residual, equilibrium and energy checks; effective overrides are
echoed in `verification.threshold_overrides`.

- `verified`: all mandatory checks pass and no caveats apply.
- `usable_with_caveats`: all mandatory checks pass with named caveats and
  remedies.
- `failed`: a mandatory check failed or could not be evaluated. Status is error,
  exit code is 8, error code is `verification_failed`, and the result, report and
  failed check list carry no verified claim.

`result.json` contains an explanation with intent, inputs and units, assumptions,
method and execution, results with extreme locations, verification definitions,
what was not checked, prohibited conclusions, descriptive acceptance outcome,
caveats, sensitivity, next steps, plots and reproduction. See
`docs/agent-usage.md` for the complete contract.

## Resource profiles

| profile | threads | memory | timeout |
|---|---|---|---|
| eco | 2 | 2048 MB | 300 s |
| balanced | half hardware threads | 4096 MB | 600 s |
| max | hardware threads minus two | 8192 MB | 1200 s |

Threads are capped to the hardware thread count. Override per job with the
`resources` block or CLI flags. `force: true` allows an intentional over-memory
run. Batch runs cap the sum of running child threads and estimated memory and
terminate children over budget or timeout.

## Repository layout

```text
include is public through src/ (installed under include/crucible)
src/                 solver kernel, CLI, MCP, schemas logic and agent contract
tests/               137 Google Test checks (kernel, verification, contract, plots, MCP, C ABI, modal) plus C ABI smoke
schema/              job-v1 and result-v1 JSON schemas
examples/            sample jobs, small lug bracket mesh and batch manifest
docs/agent-usage.md  full agent and contract reference
scripts/             resource measurement, baseline, scale benchmark and token budget probe
python/              thin Python CLI wrapper, tests and batch study example
src/crucible_c.h    versioned C ABI for inspect, validate, plan, run, result and cancel
cmake/               package configuration template
```

## Tests and resource baseline

```sh
ctest --test-dir build --output-on-failure
python3 scripts/measure_resources.py --quick
python3 scripts/measure_resources.py --baseline scripts/resource-baseline.json
python3 scripts/benchmark_scale.py --quick
python3 scripts/benchmark_scale.py
```

The suite covers elements, patch tests, beam, Cook membrane, plate with hole,
thermal analytical cases, preconditioners, verification and fail-closed negative
cases, determinism and fields hash, drift, report rendering from result alone,
plot metadata and PNG validity, MCP tool generation and structured errors.

## Roadmap and limitations

Progress events with pollable status, acceptance criteria, `check`,
convergence studies with GCI, validated scope packs, `vv_manifest.json`,
declared `mm-t-s` static and modal units, optional CHOLMOD/MUMPS solver backend
plugins, iterative shift-invert modal scaling validated to a 110k DOF T10
benchmark, a versioned C ABI, a thin Python CLI wrapper and built-in V&V
benchmarks are available. Artifact archive packaging remains planned. Further
planned families include transient dynamics, nonlinear, contact, buckling,
plasticity, adaptive refinement, thermoelastic coupling and project
applications.

Current limits: static and modal accept SI or mm-t-s; thermal accepts SI only.
2D thermal is Q4 only, 3D thermal is T10 only, modal is Q4/T4/T10 only, modal
benchmarks are validated through 110,565 DOF, no GPU or WASM solving, and C ABI
calls are serialized per process. See `docs/agent-usage.md` for the complete
list.

## License

MIT License. See [LICENSE](LICENSE).
