# CrucibleFEA Architecture and Roadmap Review

Date: 2026-12-19

Status: architecture review and roadmap. No product source files were changed by this engagement.

Review inputs: repository reading, build and test execution, measurements on one workstation, research on agent tool design and solver backends, and synthesized inputs from the planner, technical lead and product manager specialists.

## 0. How to read this review

Evidence is labelled as:

- **Observed**: read directly in source, configuration or tests, with file:line references.
- **Measured**: produced by commands run for this review on the stated hardware. Raw records and disposable scripts are listed in Appendix A.
- **Inferred**: reasoned from observed or measured evidence; the inference is stated.
- **Open**: requires a stakeholder decision before implementation.

The token baseline uses `tiktoken` 0.14.0 with the `o200k_base` encoding as a named proxy tokenizer. It is not a measurement on every target agent model or host harness. Byte counts are exact. Token counts for identical payloads are deterministic for this tokenizer.

Measurement hardware: Apple M5, 10 hardware threads, 16 GB RAM, macOS 26.5.2. Build: Release, OpenMP, Eigen3 backend enabled. Each benchmark run was capped at 8 GB process RSS and 10 minutes wall time, except a 217k DOF attempt described below that finished in 17 seconds.

## 1. Engagement, requirements and boundaries

The target user is a lean engineering consultancy. Agents prepare and run many feasibility and design-check studies on laptops and workstations, up to roughly 200k DOF, and an engineer signs off. The validity bar is auditable internal V&V: deterministic checks, convergence evidence, validated scope and artifact packs suitable for sign-off. It is not external certification.

The agent interface direction agreed in the interview is:

- CLI first with a tightly token-priced skill and contract.
- Thin MCP wrapper only as an optional surface for shell-less clients.
- Python and HTTP as later, demand-driven layers.
- Deterministic code owns validation, retries and verification. The agent plans and interprets.

The language question is fully open: compare staying in C++20, a full Rust rewrite and a hybrid on equal criteria (performance, validity, agent token leverage, maintainability, ecosystem, packaging and migration risk). Benchmarks use the shipped cases plus synthetic 3D T10 and H8 meshes. No client data was available.

### Explicit non-goals

- No product source, schema or configuration edits in this engagement.
- No rewrite, no new physics promotion, no GPU, WASM, cloud or 1M DOF work.
- No mandatory heavy dependency or closing of the MIT core.
- No token reduction that hides verification evidence, caveats or limits.
- No external certification or legal compliance audit.
- No go-to-market, pricing or human UI work.

### Assumptions

- The structured synthetic cantilever is a benign benchmark, not a substitute for industrial mesh quality. Results are reported as measured on these meshes only.
- One maintainer with agent support is the effort baseline.
- Existing v1 job and result contracts remain backward compatible within v1. Additive output fields are acceptable; breaking changes need a schema version bump, ADR, docs and tests.

## 2. Executive assessment

CrucibleFEA has a stronger foundation than most small FEA tools. The single capability registry, fail-closed verification model, atomic output publication, bounded resource profiles and deterministic structural field hashes are real differentiators for agent-driven work. The 104-test suite passes. The CG path reaches a verified 217,107 DOF T10 static solve in 17.3 seconds and 2.36 GB under the default balanced profile; an explicit IC(0) preconditioner does it in 12.2 seconds and 1.94 GB. That is better than the architecture review hypothesis expected.

It is not yet safe for an engineer to sign results from, and the agent token contract is expensive. Four measured defects are trust-breaking:

1. **H8 through the job contract segfaults** in result postprocessing. Every tested H8 size crashed. The H8 kernel tests pass, so this is a contract-path coverage gap.
2. **Thermal 2D is nondeterministic.** The same job produced four different `fields_hash` values across thread counts and repeated 8-thread runs. The structural determinism invariant does not hold for 2D thermal.
3. **Thermal 3D default selection fails at 94,575 DOF.** The estimator overstates memory by about 26x for 3D thermal, forces CG with SSOR, and CG fails to converge (exit 6). Direct Eigen under the max profile verifies in 1.72 seconds and 266.8 MB.
4. **The plan and solver contract disagree.** `plan` reports IC(0) for auto CG while runtime selects Block Jacobi. Auto also picks direct Eigen when CG with IC(0) is 3 to 5 times faster. Nonconvergent CG exits 6 with no verification bundle, bypassing the mandatory `solver_convergence` check that the registry and docs promise would exit 8.

The smallest agent workflow is token-heavy. A single `run` command returns 30,932 bytes (8,085 tokens for static, 5,777 for modal and 5,999 for thermal), of which 4,471 tokens in the static case are narrative explanation containing duplicate verification and plot data. The warm six-command CLI workflow costs 9,637 tokens. MCP returns every payload twice in `content[].text` and `structuredContent`: an MCP `run` costs 16,435 tokens. The target of a 40 percent end-to-end reduction is reachable without hiding evidence, but only by changing the default response shape and adding a compact summary that carries verdict, failed checks and caveats.

Recommended direction:

- Do **not** rewrite in Rust now. Stay in C++20 for the numerical core, keep MIT and optional heavy backends, and invest the time in correctness, V&V product, estimator and agent contract. A full rewrite would delay the items that actually block adoption and has no agent token benefit.
- Fix the four trust defects and reconcile the solver contract first.
- Ship an auditable V&V layer: acceptance criteria with a deterministic `check` outcome, validated scope registry, benchmark and convergence evidence, versioned pack, and declared units with conversion audit trail.
- Make the agent default lean: compact capabilities, a concise `run` response that still carries verification evidence, a richer `result --summary`, schema enums and defaults, a job scaffold from `inspect`, and a single MCP payload.
- Improve solver selection and iterative preconditioning before adding an optional direct backend. The measured 200k T10 path is already within 8 GB and 300 seconds on this workstation.

### Ranked weaknesses and gaps (top 10)

1. **H8 contract path crash.** A supported element segfaults in result postprocessing (`cli_run.hpp:485-489`), blocking H8 industrial use and undermining trust in all element claims.
2. **Thermal 2D nondeterminism and penalty validity.** Thread-count-dependent `fields_hash` breaks the determinism invariant; penalty scaling makes equilibrium pass or fail with load magnitude (`thermal.hpp:188-216`, `357-360`; `sparse.hpp:104-133`).
3. **Thermal 3D default path and 2D dense fallback.** Analysis-unaware estimator and solver routing choose a failing CG path at 95k DOF, while direct Eigen is fast and small; explicit 2D eigen silently runs dense Cholesky with a wrong memory estimate (`job.hpp:1185-1223`, `thermal.hpp:367-380`).
4. **Plan and solver contract diverge.** Plan reports IC(0) while runtime chooses Block Jacobi; auto selects the slower direct factor; CG nonconvergence exits 6 with no verification bundle instead of the documented mandatory-check exit 8 (`job.hpp:1209-1214`, `fea.hpp:462-479`, `cli_run.hpp:688-693`).
5. **No acceptance outcome or real V&V pack.** Every run is descriptive; `vv_pack` is a label; there is no validated scope registry, benchmark catalog, trusted convergence command or pack manifest for sign-off.
6. **Verification blind spots and input traps.** No reaction or global force balance, stress recovery sanity, modal orthogonality or rigid-body check; zero-load jobs verify silently; convection defaults `T_inf` to 0 K; SI-only units force manual conversion with no audit trail.
7. **Agent payload cost and duplication.** Run is 8,085 tokens for static and 5,777 to 5,999 for modal and thermal, with duplicated explanation data; MCP doubles run to 16,435; capabilities 3,244; summary omits check and caveat evidence; workflow needs 6 to 7 calls.
8. **Estimator, preflight and loader fragility.** Estimate errors run from 0.59x to 26x depending on path; full mesh parse happens before budget rejection; Gmsh and JSON loaders lack caps and fuzzing; monitoring cannot interrupt direct factorization, modal iteration or thermal assembly.
9. **Scale and throughput limits beyond one benign path.** Serial CSR sort is 1.25 seconds at 217k; serial preconditioner and vector work limit 8-thread speedup to 1.3x to 2.1x; direct factorization single-threaded; H8, modal 200k and thermal 200k are unverified; modal diagnostics hide iterations and time.
10. **Maintainability and evidence portability.** Oversized headers, global mutable state (`fea_types.hpp:18-30`, `81-84`), untested dormant headers installed as API (`CMakeLists.txt:159-160`), absolute-path drift provenance, 15 MB plots and 20 MB base64 HTML per run, narrow CI without token or large-mesh regression gates.

### Ranked improvement opportunities (top 10)

1. **Concise evidence-carrying `run` response plus a richer under-1k `result --summary`.** Largest safe token reduction (about 7,000 tokens per static job) while keeping check ids, failed checks, remedies, caveats and verdict inline.
2. **Single-copy MCP responses with async run, status, progress and cancel.** Halves MCP run tokens, stops blocking the host session and removes hidden temp leaks on cancellation.
3. **Scoped `capabilities`, schema enums/defaults, inspect scaffold and guided prepare/run.** Cuts cold-start tokens, job authoring errors and redundant validate/plan calls.
4. **Acceptance criteria and deterministic `check`.** Converts a descriptive run into a signable pass, fail or unknown outcome with margin and source; highest product value after trust fixes.
5. **Validated scope registry, benchmark library, working convergence/GCI and V&V artifact pack.** Makes internal V&V auditable and gates every future element or physics promotion.
6. **Unified solver policy and analysis-aware estimator.** Shared selector for plan and runtime, IC(0) preferred in the measured range, calibrated memory model, deterministic parallel CSR and preconditioner work; optional backend interface after benchmarks.
7. **Declared unit systems with conversion audit trail.** Removes silent mm and MPa conversion risk and retry cost for the target consultancy.
8. **H8, modal and thermal hardening with 200k benchmark suite and diagnostics.** Cancellation, phase timings, true modal iterations, residual history, actual peak RSS and thread hash tests.
9. **Provenance relocation, compressed plots and report, loader fuzzing and CI gates.** Smaller deliverables, portable audit evidence, bounded inputs and regression protection for token and correctness budgets.
10. **Optional C ABI seam, Python wrapper and backend plugin boundary.** Demand-driven integration without complicating the default MIT build or core solver.

## 3. Strengths to preserve

Ranked by value to the industrial wedge.

1. **Single capability registry.** `src/registry.hpp` drives commands, analyses, maturity, checks, plots, explanation sections, exit and error codes, verdicts and generated MCP tool schemas (`registry.hpp:104-171`, `266-394`). `validate_registry()` runs at `capabilities` and `mcp` startup, and tests reject incomplete declarations (`tests/fea_test.cpp:3158-3193`). This is the right backbone for a machine-readable contract.
2. **Fail-closed verification with solver-owned thresholds.** Mandatory checks, tightening-only overrides, verdict vocabulary, exit 8 and stripping of plots and field files on verification failure are real and tested (`src/verification.hpp:418-443`, `cli_run.hpp:1017-1040`, `tests/fea_test.cpp:3247-3423`, `3636-3735`). Errors carry definitions, consequences and remedies, not just numbers.
3. **Deterministic structural path.** Parallel assembly writes per-thread buffers merged in thread order (`src/fea.hpp:50-52`, `193-206`). Measured `fields_hash` was identical across 1, 2, 4, 8 and 5 threads for T10 Eigen and CG IC(0), and Block Jacobi t1 versus t8. This must remain an invariant for every new path.
4. **Resource safety and atomic output.** Profiles (`runtime.hpp:66-89`), preflight estimate, deadlines, RSS telemetry (`runtime.hpp:260-297`), scoped cancellation, pid-tagged temp siblings, overwrite backup and rename publication (`cli_run.hpp:103-141`), plus process-level batch caps (`cli_run.hpp:1334-1747`). Batch ran 6 jobs with all outcomes in 7.19 seconds with bounded threads and memory.
5. **Honest contract and errors.** Compact JSON stdout, solver logs redirected to `logs/solver.log`, strict unknown-key rejection, allowed-value hints, available physical set names (`job.hpp:758-768`, `map_keys_hint`), skipped-element recording and fail-closed validation (`job.hpp:812-829`, `tests/fea_test.cpp:3212-3246`). `prohibited_conclusions` and `not_checked` are unusually good for sign-off hygiene.
6. **Verified CG scalability.** The measured 217k DOF T10 static case verifies with residual around 8e-10, equilibrium and energy checks passing, in 17.3 seconds and 2.36 GB using only open source C++ and OpenMP. Explicit IC(0) reduces this to 12.2 seconds and 1.94 GB.
7. **Self-contained, forkable delivery.** Optional Eigen, built-in rasteriser and PNG writer, install/export CMake package, MIT license, small relevant test surface (20,341 lines of headers and sources, 3,740 lines of tests).

## 4. System map and current workflow

| Component | Files | Role |
|---|---|---|
| Capability registry and contract | `src/registry.hpp`, `schema/job-v1.schema.json`, `schema/result-v1.schema.json` | Single source for analyses, checks, plots, exits, errors, tool schemas; SI-only job schema |
| Job loading and validation | `src/job.hpp` | Strict JSON job parse, mesh resolution, selector validation, planning |
| Mesh and IO | `src/mesh.hpp`, `src/gmsh_io.hpp`, `src/crucible_fea.cpp:309-561`, `src/loads_3d.hpp` | Gmsh v4.1 ASCII import (T3/T4/H8/T10), 2D mesh JSON, surface loads |
| Elements and assembly | `src/elements.hpp`, `src/elements_3d.hpp`, `src/locking_mitigation.hpp`, `src/fea.hpp:27-260` | Q4/Q8/T3/bar/H8/T4/T10 stiffness, T10 material sets, deterministic triplet merge |
| Sparse and solvers | `src/sparse.hpp`, `src/solver.hpp`, `src/preconditioners.hpp`, `src/crucible_fea.cpp:30-152` | COO to CSR, CG, dense Cholesky, optional Eigen SimplicialLDLT, Jacobi, SSOR, IC(0), Block Jacobi |
| Dynamics, thermal, planned physics | `src/dynamics.hpp`, `src/thermal.hpp`, `src/thermal_3d.hpp`, `src/contact.hpp`, `src/nonlinear.hpp`, `src/buckling.hpp`, `src/plasticity.hpp` | Modal subspace iteration, Newmark, 2D Q4 thermal, 3D T10 thermal, dormant physics |
| Verification and explanation | `src/verification.hpp`, `src/explanation.hpp`, `src/postprocess.hpp`, `src/plots.hpp`, `src/png.hpp` | Checks, verdict, deterministic narrative, Markdown/HTML report, PNG plots, VTK |
| Runtime and CLI | `src/runtime.hpp`, `src/cli_run.hpp`, `src/main_crucible.cpp` | Profiles, cancellation, deadlines, inspect/validate/plan/run/result/report/batch/mcp |
| MCP wrapper | `src/mcp.hpp` | stdio JSON-RPC generated from registry, in-process tool execution |
| Tests, CI, scripts | `tests/fea_test.cpp`, `.github/workflows/ci.yml`, `scripts/measure_resources.py` | 104 tests, Ubuntu and macOS CI, simple resource baseline |

### Current routine workflow

`capabilities`, `inspect`, write job, `validate`, `plan`, `run`, `result --summary`, `report`. Each of `validate`, `plan` and `run` independently loads the mesh and validates the job (`cli_run.hpp:183-229`, `574-591`). `run` writes field files, plots, `verification.json`, `report.md`, a base64 HTML report and `result.json`, then prints the full result manifest to stdout (`cli_run.hpp:1134-1184`). The schema is SI only (`job.hpp:331-340`).

### Invariants that must not be broken

- Mandatory verification checks and thresholds are solver-owned. Jobs may tighten only.
- A failed mandatory check exits 8 with `verification_failed`, writes no verified claim, no plots and no field outputs.
- Deterministic engineering values and `fields_hash` for the same job, mesh, build and platform.
- Atomic output staging and publication; no overwrite without explicit consent.
- Resource caps, deadlines and cancellation must prevent runaway jobs.
- MIT license, offline operation and forkable lean core. Optional backends and SDK extras only.
- v1 job and result compatibility; breaking contract changes require a version bump, ADR and tests.
- No silent skipping of unsupported mesh elements for stable analyses.
- Never claim fitness, certification or acceptance when no acceptance criteria were evaluated.

## 5. Measured performance, memory and scaling

### Benchmark set

Structured cantilever block, L=1.0 m, H=0.25 m, W=0.10 m. T10 grid g8 to g16 corresponds to 29,835 to 217,107 DOF. H8 g20 to g32 covers 56,133 to 217,107 DOF. Shipped lug cases are static (8,664 DOF), CG, modal and thermal. Full row data is in Appendix A and the scratch `measured_summary.json`.

### Headline results

| Case | Solver / preconditioner | Iterations | Threads | Wall s | Peak RSS MiB | Plan estimate MiB | Estimate / actual |
|---|---|---:|---:|---:|---:|---:|---:|
| shipped lug static | Eigen | 0 | 5 | 0.40 | 142.0 | 191 | 1.35 |
| shipped lug static CG | CG / IC(0) | 225 | 5 | 0.40 | 113.9 | 147 | 1.29 |
| shipped lug modal | Eigen / subspace | 8 subspace (log) | 5 | 0.68 | 150.0 | 191 | 1.27 |
| shipped lug thermal | Eigen | 0 | 5 | 0.12 | 50.5 | 191 | 3.78 |
| T10 g8 static | Eigen | 0 | 5 | 3.92 | 532.3 | 917 | 1.72 |
| T10 g10 static | Eigen | 0 | 5 | 12.58 | 1090.0 | 2676 | 2.46 |
| T10 g12 static | Eigen (max profile) | 0 | 8 | 37.73 | 2033.8 | 6956 | 3.42 |
| T10 g12 static | CG / Block Jacobi | 2340 | 5 | 5.80 | 1094.4 | 1213 | 1.11 |
| T10 g12 static | CG / IC(0) | 686 | 5 | 4.14 | 1098.9 | 1213 | 1.10 |
| T10 g14 static | CG / Block Jacobi | 2730 | 5 | 10.77 | 1691.0 | 1886 | 1.12 |
| T10 g16 static | CG / Block Jacobi | 3126 | 5 | 17.27 | 2363.1 | 2782 | 1.18 |
| T10 g16 static | CG / IC(0) | 965 | 5 | 12.17 | 1941.9 | 2782 | 1.43 |
| T10 g10 modal, 5 modes | Eigen / subspace | 8 subspace (log) | 5 | 20.49 | 1374.2 | 2676 | 1.95 |
| T10 g8 thermal | Eigen | 0 | 5 | 0.29 | 69.2 | 917 | 13.25 |
| T10 g12 thermal | Eigen (max profile) | 0 | 8 | 1.72 | 266.8 | 6956 | 26.07 |
| T10 g12 thermal default | CG / SSOR | did not converge | 5 | 9.58 (exit 6) | 106.4 | 1213 | 11.4 |
| Q4 2D thermal 2,626 nodes, large flux | CG / Jacobi | 149 | 5 | 0.11 | 48.7 | 74 | 1.52 |
| Q4 2D thermal explicit eigen | dense Cholesky | 0 | 5 | 1.55 | 153.8 | 90 | 0.59 |
| H8 g20, g25, g32 | n/a | n/a | n/a | crash | n/a | n/a | n/a |

### Target-scale assessment

- **200k DOF static T10:** met on this synthetic model under the default balanced profile. 217,107 DOF verified in 17.3 seconds, 2.36 GB RSS, 5 threads, 3,126 CG iterations. Explicit IC(0) gives 12.2 seconds and 1.94 GB. Memory estimate is within 18 to 43 percent above measured. This is a real strength, with the caveat that a regular structured cantilever is easier than an industrial CAD mesh.
- **200k DOF H8 static:** attempt blocked by the H8 contract segfault at all tested scales. The H8 kernel path works in unit tests and in the legacy bench driver, but the contract path is not usable.
- **Modal:** measured to 56,133 DOF and 5 modes (20.5 seconds, 1.37 GB, 8 subspace iterations). 200k modal was not run because the direct factor cost and subspace memory were estimated above the 8 GB cap; plan rejects or promises CG fallback, but modal ignores `solver: cg` and `EigenLDLTFactor` is still used if Eigen exists (`dynamics.hpp:750-761`). This is a contract gap, not just an unmeasured gap.
- **Thermal 3D:** measured to 94,575 DOF (1.72 seconds, 266.8 MB with max profile and Eigen). The default path fails for the wrong reason because of estimator and solver-policy defects. 217k thermal was not run.

### Phase breakdown and bottlenecks

Disposable C++ harness using the same headers and library, 5 threads unless noted:

| Phase | T10 g8 Eigen | T10 g10 Eigen | T10 g12 CG Block | T10 g16 CG Block | T10 g16 CG IC(0) |
|---|---:|---:|---:|---:|---:|
| Mesh load | 19.6 ms | 16.3 ms | 28.7 ms | 60.8 ms | 59.7 ms |
| Assemble COO | 33.1 ms | 39.5 ms | 68.9 ms | 160.5 ms | 145.3 ms |
| COO to CSR | 142.8 ms | 279.8 ms | 486.5 ms | 1245.1 ms | 1235.9 ms |
| Preconditioner setup | n/a | n/a | 8.0 ms | 25.1 ms | 264.6 ms |
| Factorization or solve | 3181.2 ms | 10833.2 ms | 4023.6 ms | 13024.9 ms | 9797.3 ms |
| Back substitution or 1 RHS | 16.2 ms | 37.9 ms | n/a | n/a | n/a |
| Postprocess stresses | 0.5 ms | 0.7 ms | 1.1 ms | 2.5 ms | 2.5 ms |

Ranked bottlenecks:

1. **Direct Eigen factorization dominates.** More than 90 percent of solve time. It is single-threaded in this build. T10 g8 wall time was 3.81 seconds at 1 thread and 3.55 seconds at 8 threads, about 1.07x speedup, while assembly improved from 33 ms to 18.7 ms and factorization did not move. Memory also grew from 484 MiB to 538 MiB with threads due to per-thread assembly buffers.
2. **CG iterations dominate iterative runs.** T10 g16 solve is 13.0 seconds of 17.3 seconds total with Block Jacobi. SpMV parallelizes, but vector updates, Block apply and IC(0) apply are serial (`preconditioners.hpp:299-319`, `453-489`). T10 g16 Block wall time: 28.83 seconds at 1 thread, 19.71 at 2, 17.27 at 5, 13.74 at 8 (2.1x speedup). IC(0) is faster in iterations and wall time, but its apply is serial and includes a mutable work buffer (`preconditioners.hpp:182-183`, `299-319`), limiting scaling; g10 IC(0) went from 2.72 seconds at 1 thread to 2.11 at 8 (1.29x).
3. **Serial CSR conversion.** `COOMatrix::to_csr` builds an entry struct copy, runs a serial `std::sort`, then merges duplicates with floating-point additions in sort order (`sparse.hpp:91-138`). It costs 1.25 seconds at 217k DOF, about 7 percent of total, and grows with triplet count. Assembly memory includes three 16-byte copies of every triplet (`resource_estimate.hpp:108-110`).
4. **Modal subspace iteration.** Modal g8 with 1, 5 and 10 modes took 4.30, 5.34 and 7.77 seconds; the 8,664 DOF lug modal took 0.68 seconds. Subspace work scales with mode count: q=min(nfree, max(modes+4, 2*modes)) vectors, 2-pass M-orthogonalization and repeated `M_ff * X[k]` products (`dynamics.hpp:723`, `790-868`). Result diagnostics report iterations 0 and solve time 0 (`cli_run.hpp:783-787`), so the real 8 iterations appear only in `logs/solver.log`.
5. **Plot and report artifacts.** Every PNG is an uncompressed stored-deflate image (`png.hpp:14`, `230-305`) at 800x570 RGB, 1,368,738 bytes each. A T10 static run generated 11 plot files, about 15 MB, and `report.html` embeds them as base64 for about 20 MB per run (`explanation.hpp:866-867`). Wall time impact on small jobs is modest, but disk, IO and emailability are poor for many jobs. A deflate compressor is a cheap fix.
6. **Estimator misdirection is a bottleneck in practice.** The estimator does not directly slow a solve, but it changes solver choice and budget verdicts. At 94,575 DOF T10 static default balanced it picked CG (5.8 seconds) while max Eigen took 37.7 seconds; at 56,133 DOF it picked Eigen (12.6 seconds) while CG IC(0) took 2.4 seconds.

### Memory estimator accuracy and risk above 30k DOF

- Structural Eigen cases: estimate is conservative by 1.72x at 30k, 2.46x at 56k and 3.42x at 95k. The linear fill heuristic `nnz_est * (6 + 0.0006 * dofs) * 16 B` (`resource_estimate.hpp:121-126`) does not match observed fill and overstates it. It caused the default balanced profile to reject a 95k direct solve that actually needed 2.03 GB, and overstates direct memory for 217k by roughly an order of magnitude.
- Structural CG cases: estimate is accurate within 10 to 43 percent over measured RSS across 56k to 217k and 1 to 8 threads. This is the one regime where the estimate is close to the 25 percent target.
- Thermal 3D: estimate uses structural DOF count (3 per node) for a scalar problem (`job.hpp:1185-1223`), overstating memory by 13x at 30k and 26x at 95k. It forces CG at 95k and CG fails. At 217k the estimate would claim tens of GB for a problem whose scalar matrix is much smaller.
- Thermal 2D explicit Eigen: plan estimates sparse Eigen memory (90 MB) but runtime silently runs dense Cholesky (154 MB, ratio 0.59). Dense Cholesky memory is quadratic in nodes (`thermal.hpp:367-380`); a 10k node 2D thermal request would attempt about 1.6 GB dense, and larger would exhaust budgets while plan promises Eigen.
- Preflight order: `plan` and `run` load and parse the full mesh before estimating memory or checking the budget (`cli_run.hpp:212-229`, `574-591`; Gmsh loader reserves declared node counts at `crucible_fea.cpp:395-420`). Malformed or huge meshes can allocate before rejection. This is a high-risk assumption above about 30k DOF and needs a parser-level cap and an analysis-aware estimator.

### Solver and preconditioner findings

- **Plan and runtime preconditioner disagree.** `plan_job` assumes IC(0) for auto CG above 5,000 DOF (`job.hpp:1209-1214`), while `fea::solve` calls `auto_select_preconditioner` only when the requested preconditioner is Jacobi (`fea.hpp:552-559`), and that selector chooses Block Jacobi when nonzeros per row are at least 30 (`fea.hpp:462-479`). T10 and H8 have more than 30 nonzeros per row, so plan says IC(0) and runtime uses Block Jacobi. Measured cost: 1,909 versus 568 iterations at 56k; 3,126 versus 965 at 217k.
- **Auto solver policy favors the slower direct path.** Direct Eigen is selected whenever the conservative estimate fits. On T10 g10, Eigen 12.58 seconds versus IC(0) CG 2.43 seconds; on g12, max Eigen 37.73 seconds versus IC(0) 4.14 seconds. Direct remains important for ill-conditioned or near-singular systems, robustness and verifiable residual, but auto should use a calibrated cost model, not memory fit alone.
- **IC(0) is the strongest preconditioner measured here.** It converged in 568 iterations at 56k and 965 at 217k, versus Block Jacobi at 1,909 and 3,126. Block Jacobi is the current runtime auto choice on 3D.
- **Eigen backend limitations.** `SimplicialLDLT` is single-threaded, has no explicit ordering strategy, symbolic reuse or multi-RHS support. Each call rebuilds an Eigen triplet list and sparse matrix from CSR (`crucible_fea.cpp:30-77`), adding memory and copy time. The `EigenLDLTFactor` class can reuse a factor for multiple RHS and modal already exploits this once.
- **Good news on determinism.** Structural Eigen and CG gave identical `fields_hash` across thread counts for the tested cases. CG iterations, SpMV rows and vector reductions are deterministic despite OpenMP because rows are assigned statically and reductions are serial. Any new backend or parallel reduction must preserve this or declare a thread-dependent determinism limit.
- **Diagnostics are incomplete.** Result has iterations, converged, solve time and used path for static/thermal. Modal reports zeros. There are no phase timings, preconditioner setup time, residual history, true versus recursive residual tracking in CG, or measured-versus-estimated memory in result. `solve_time_ms` includes assembly and postprocess (`fea.hpp:481-640`), so it is not a pure solve diagnostic. This makes audit and tuning harder than necessary.

## 6. Validity, V&V and quality audit

### Mandatory checks audit

Definitions and thresholds are in `src/verification.hpp:18-22`, `177-220`, `445-480`, `482-787`.

| Check | Definition and normalization | Solver-owned tolerance | Failure consequence | Test coverage | Blind spots |
|---|---|---|---|---|---|
| `mesh_validity` | Invalid element count from Jacobian, measure, connectivity, finite coordinates; Q4/Q8/T3/H8/T4/T10 | 0 | Results meaningless | `tests/fea_test.cpp:551-566`, `3247-3345` | T10 sampled at 4 interior points only (`verification.hpp:333-365`); no alternative quality criteria, skew/aspect, self-intersection, duplicate nodes or non-manifold tests |
| `boundary_resolution` | Count of matched nodes or faces; every condition must resolve; at least 1 target | >=1 and all resolved | Load or constraint missed | `tests/fea_test.cpp:3247-3345`, negative selector tests | Node/face count only; does not verify face normal orientation, duplicate constraints or conflicting values |
| `finite_values` | Count of NaN or Inf in displacements, stresses, temperatures, frequencies, mode shapes | 0 | No conclusion valid | Negative test with NaN `3247-3345` | Does not check near-overflow or negative temperatures/frequencies by physics |
| `linear_residual` | `norm2(K u - f)/norm2(f)` on the matrix and RHS solved after BCs | 1e-8 direct, 1e-7 CG | Equations not satisfied | `VerificationTest`, `SolverComparisonTest` | Normalized by total `f`, which includes penalty terms in 2D thermal; no true residual recomputation inside CG; no condition-number or backward-error context |
| `equilibrium` | Free-DOF residual `norm2((K u - f)_free)/norm2(f_free)` | 1e-6 | Free nodes not balanced | `tests/fea_test.cpp:312-338`, `3247-3345` | 2D thermal penalty makes this load-magnitude dependent (10 W fails, 1e6 W passes); no global reaction-force balance or moment balance check |
| `energy_balance` | `abs(0.5 u^T K u - 0.5 u^T f)/max(...)` | 1e-6 | Work-energy inconsistency | `EnergyBalanceTest`, verification tests | Algebraically guaranteed by the linear solve after elimination; weak independent evidence; 2D thermal penalty interpretation is awkward |
| `solver_convergence` | CG iterations <= max and converged flag; direct passes on return | cg_max_iter, converged | Plausible inaccurate result | Unit test calls verify directly after nonconverged CG `3247-3345` | Unreachable in CLI for CG because `run` fails earlier with exit 6 (`cli_run.hpp:688-693`, `837-847`); modal has no convergence check |
| `mode_count` | Finite modes found >= 1 and <= requested; fewer than requested is caveat | 1..requested | Modal model unsolved | Modal tests `1523-1600`, `2306-2390` | Allows 0 Hz and near-zero rigid-body frequencies; measured underconstrained modal passed mode_count with 0 and 2.5e-4 Hz modes |
| `eigen_residual` | Max over modes of `norm2(K phi - omega^2 M phi)/max(norm2(K phi), omega^2 norm2(M phi))` on reduced free system | 1e-3 | Frequencies unreliable | Modal tests; measured residual 2.6e-5 lug, 9.2e-6 and 7.6e-6 T10 | No mass orthogonality, repeated-frequency, participation-mass or subspace convergence check; singular K residual can evaluate to 1 and fail closed, but detection is late (29.25 seconds on 30k underconstrained model) |

Threshold rationale is not documented beyond constants and prose definitions. Tolerances are fixed magnitudes, not tied to problem scaling or condition number. They are conservative enough to catch gross solve errors, as the fail-closed tests show, but they mostly verify that the solver solved the system it assembled. They do not verify that the system models the physical problem correctly.

### Measured validity failures and inconsistencies

1. **H8 segfault.** `cli::stress_element_centroid` (`cli_run.hpp:457-498`) adds `num_hexes()` while advancing the offset and has no H8 branch (`485-489`), then treats the H8 stress index as a tet index with a negative offset. lldb stopped at `cli::stress_element_centroid` with EXC_BAD_ACCESS. H8 g20, g25 and g32 contract runs all terminated with SIGSEGV. H8 kernel tests exist (`tests/fea_test.cpp:568-785`) but no H8 job contract test does.
2. **Thermal 2D determinism.** `thermal::assemble_thermal` creates per-thread COO buffers and merges them under `#pragma omp critical` (`thermal.hpp:188-216`). Merge order depends on thread scheduling, so the later `std::sort` sees duplicate entries in different order and floating-point summation differs (`sparse.hpp:124-133`). Measured Q4 2D thermal 2,626 nodes, large flux: three repeats at 1 thread produced the same hash `e7b335ff...`; three repeats at 8 threads produced three different hashes `a4971c...`, `3b9cbc...`, `9a4c8d...`. The small-flux failed run also produced different hashes at 1 and 8 threads. This violates the determinism invariant.
3. **Thermal 2D equilibrium scale dependence.** Same mesh and solver: 10 W nodal flux failed `equilibrium` with value 0.0242 while `linear_residual` passed at 8.96e-11; 1e6 W passed `equilibrium` at 4.15e-7. Cause: 2D thermal uses penalty BCs (`thermal.hpp:225-248`, `357-360`) and keeps penalty terms in `K` and `f`; CG stops on residual relative to penalty-dominated `||f||`, so the free-DOF equilibrium residual relative to the small physical load is far above 1e-6. The check is fail-closed, which is good, but it rejects valid low-load jobs for the wrong reason and makes the outcome load-scale dependent. Structural and 3D thermal use elimination (`fea.hpp:376-409`, `thermal_3d.hpp:210-235`).
4. **Thermal 3D default fails at 95k DOF.** Plan selects CG because the structural-DOF estimator predicts 1,213 MB and direct 6,956 MB above the 4,096 MB balanced budget. CG with SSOR runs 9.58 seconds, does not converge within its iteration limit and returns exit 6 `solver_error`. With `--profile max`, Eigen solves and verifies in 1.72 seconds and 266.8 MB. The solver itself is fine; selection is wrong.
5. **Thermal 2D explicit eigen silently runs dense Cholesky.** `cli_run.hpp:830-836` passes only a boolean `use_cg` to `thermal::solve_thermal`, and `thermal.hpp:367-380` chooses CG or dense Cholesky only. A job with `"solver":"eigen"` reports `used: "cholesky"`, uses 153.8 MB against a 90 MB estimate, and would not scale.
6. **Nonconvergence exit taxonomy.** `run` intercepts nonconverged CG with `job::fail(6, "solver_error", ...)` before building a verification bundle (`cli_run.hpp:688-693`); 3D thermal CG failure does the same (`cli_run.hpp:925-928`). The resulting `result.json` has no verification, no explanation and no `fields_hash`; measured `cg1_nonconverged` exited 6 with a 455-byte error manifest. This contradicts the registry claim that mandatory checks including `solver_convergence` produce exit 8 with `verification_failed` (`registry.hpp:61-67`, `107-117`, `328-347`), and README/SKILL wording.
7. **Silent `T_inf` default.** `job.hpp:566-567` defaults `T_inf` to 0.0 K for every boundary condition; validation has an empty conditional block at `1001-1003`. A convection job with `h=100 W/m2K` and no `T_inf` ran and was reported `verified` with minimum temperature 275.08 K. The number looks plausible; the ambient condition was never stated.
8. **Zero-load job passes as verified.** A static job with constraints and no load returned `verified` with every check value 0 and no caveat (measured). A force applied only at a constrained node returned `usable_with_caveats` with `zero_displacement_with_load`, which is good. Missing load should be an explicit caveat or acceptance discussion, not silently verified.
9. **Underconstrained modal is slow and implicit.** One node fixed on a 3D T10 model produced frequencies 0, 2.5e-4 and 3.4e-4 Hz in the first three modes; `mode_count` passed and `eigen_residual` failed with value 1, exit 8. Fail-closed works, but the run took 29.25 seconds, the diagnostics do not name rigid-body or zero modes, and there is no early singular or zero-pivot mode check.
10. **Units risk.** SI-only is enforced (`job.hpp:331-340`, schema `units` const SI) with a helpful error. Lean consultancies commonly work in mm, t, s and MPa; requiring agents to convert silently causes error and retry cost. There is no declared unit system, no conversion audit trail, and the `units` schema cannot express alternatives. This is a validity risk, not just convenience.
11. **Loader and robustness limits.** JSON parsing limits nesting to 64 (`json.hpp:343-344`) but reads the entire file into memory (`json.hpp:414-420`). The Gmsh loader reserves declared node counts and allocates tag vectors without caps (`crucible_fea.cpp:395-420`) and uses `node_map.at` (`471`), which throws out of range and is caught as `mesh_error`. There are no fuzz, malformed input, extreme element count or resource exhaustion tests.
12. **Drift provenance is path-dependent.** Reproducibility stores absolute job and mesh paths; `drift_check` re-hashes those paths (`cli_run.hpp:231-296`). Moving a run directory to another machine or reorganizing inputs reports missing or modified files even when hashes match content.

### Code verification, solution verification and validation coverage

| Layer | Current coverage | Gap |
|---|---|---|
| Code verification | Patch tests for Q4/Q8/T10 (`tests/fea_test.cpp:268-311`, `393-441`, `2035-2060`), analytical cantilever/cook/plate/thermal cases, element symmetry and rigid-body tests, H8/T4/T10 kernels, thermal analytical cases, modal slender cantilever (`1558-1600`) | No shipped manufactured-solution suite or benchmark library exposed through the contract; no automated convergence order check; no reaction/global equilibrium check; no stress recovery verification; T10 and thermal patch coverage narrower than 2D |
| Solution verification | Per-run checks above, CG convergence flag, deterministic fields hash, modal eigen residual | No discretization error estimate, GCI command, iteration/residual history, true residual tracking in CG, time-step or nonlinear solution verification; 2D thermal and modal diagnostics incomplete |
| Validation | Ship cases and unit tests vs analytical references; documented limits and prohibit conclusions | No validated scope registry beyond a string (`vv-static-v1`, `vv-modal-v1`, `vv-thermal-v1`); no benchmark catalog with expected values and tolerances; no accepted industrial validation corpus |

### Planned and dormant physics audit

| Header | Unit tests | Wired to contract | Assessment |
|---|---|---|---|
| `locking_mitigation.hpp` | Yes (SRI, B-bar tests `939-1134`) | Yes via `integration` job field (`fea.hpp:73-80`) | Keep, maintain |
| `contact.hpp` | Yes (`1135-1256`) | No, only legacy `solve_with_contact` (`fea.hpp:671-834`), not registry callable | Harden or defer. 2D only, legacy penalty contact, no contact verification checks |
| `nonlinear.hpp` | Yes (`1257-1376`) | No | Defer. 2D geometric nonlinearity only, no convergence/verification bundle |
| `dynamics.hpp` Newmark | Yes (`1470-1522`) | No; modal is wired, transient is not | Defer transient. Keep modal; fix diagnostics |
| `buckling.hpp` | Yes Q4 and T10 (`2516-2590`) | No | Defer. Needs eigen verification, loads and V&V pack |
| `plasticity.hpp` | Yes return map and T10 bar (`2591-2650`) | No | Defer. 3D J2 only, small tests; needs materials and incremental convergence checks |
| `thermal_3d.hpp` radiation/transient | Yes (`2391-2465`, `2651-2702`) | Radiation and transient not callable; steady T10 is callable | Keep steady path; defer other paths with V&V |
| `adaptivity.hpp` | No | No | Remove from installed set or quarantine. SPR implementation is weighted nodal averaging of centroid stresses (`adaptivity.hpp:31-110`), not the claimed least-squares patch recovery; only 2D Q4/Q8 |
| `convergence.hpp` | No | No | Remove or replace. `compute_gci` mixes coarse-medium differences with `h1/h2` and assumes uniform ratios (`convergence.hpp:56-93`); not trustworthy as V&V evidence |
| `interface_3d.hpp` | No | No, not included by any TU | Remove or quarantine until wired and tested |

All 104 tests pass, but they are weighted toward kernel calculations. Missing contract tests include H8 job path, thermal 2D determinism, thermal 3D default selection, batch manifest behavior, run relocation, unit handling, solver failure result shape, and any large-mesh or token-payload gate.

### Audit-ready V&V workflow required for sign-off

1. **Validated scope registry.** Versioned per analysis and pack. Lists element types, boundary condition types, material model, solver path and preconditioner, declared limits (DOF, memory, SI or declared units), known exclusions, and pack version. `vv_pack` in result and report must name an inspectable pack, not just a label string.
2. **Benchmark library.** Cases with IDs, mesh geometry or hash, analytical, manufactured or benchmark reference value, tolerance, source citation, expected solver path and expected verdict. Includes patch tests, manufactured solutions, modal frequency checks, thermal balance checks, singular and near-singular cases, mesh-quality pathologies and unit conversion cases.
3. **Convergence study and GCI.** Repeatable command that runs a mesh family through the verification gates, records quantity of interest, mesh size, observed order, Richardson extrapolation and GCI, flags oscillatory or non-asymptotic series, and never invents a value when assumptions fail. Must use only checked and tested code; `convergence.hpp` cannot be reused as-is.
4. **Acceptance criteria and `check`.** Solver-owned check outcome `pass`, `fail` or `unknown` with margin, limit source, referenced checks and evidence. Missing criteria must produce explicit `unknown` or a descriptive state, never a pass. Acceptance outcome must appear in result, verification bundle and report.
5. **Deterministic artifact pack.** Contents: `result.json`, `verification.json`, `vv_manifest.json` (pack version, scope, benchmark references, artifacts and hashes), `report.md`, `report.html`, plots, `logs/solver.log`, and input references or hashes. Pack must be reproducible from its manifest and versioned on any threshold, scope or solver-policy change. Outputs must be identical for identical inputs and thread policy; thermal 2D must join this invariant.
6. **Units with audit trail.** Job declares a supported unit system. Converted values and original values are both recorded in provenance; ambiguous or mixed systems are rejected; unsupported conversions fail validation. SI remains the default and all schema examples remain SI.

## 7. Agent token and workflow baseline

### Measurement protocol used

- Harness and model: disposable Python driver invoking the local CLI and a live stdio MCP session on one machine; the target agent harness/model is not fixed yet. The deterministic payload baseline is model-independent; any live end-to-end gate must name the model, host harness and version.
- Tokenizer: `tiktoken` 0.14.0 with `o200k_base` as a labelled proxy; raw bytes also recorded. For a live model gate, add the chosen host tokenizer or API token accounting and label it.
- Trials: payload sizes are deterministic for fixed files and paths, so one trial was used here. Live end-to-end task runs must use at least three trials and report medians for tokens, calls and wall time.
- Success definition: the agent reaches the expected verdict and engineering values with the expected `fields_hash`; every mandatory check id, failed check remedy, caveat and exit code is visible either inline or through one documented follow-up call; failed runs are never reported as verified; the agent does not invent set names or fields; correctness is checked in the same run as any token budget.
- Workflows measured in this session: cold full CLI (capabilities, inspect, validate, plan, run, result summary, report), warm full CLI (without capabilities), minimal inspect+run+summary, run only, MCP cold full, MCP run only, MCP tools list. Payloads were measured on `examples/jobs/lug_static.json`; modal and thermal `run` outputs were also token-counted.

Reference task matrix for the regression gate:

| ID | Reference task | Paths | Baseline status | Success gate |
|---|---|---|---|---|
| R1 | 2D static Q4 job on a generated mesh from inspect to verified result | CLI and MCP | Protocol defined; payload pattern measured on 3D static; 2D static run not separately measured | Correct verdict and values, fields hash matches, check ids visible, bounds met |
| R2 | 3D static T10 at medium scale (shipped lug plus g12 synthetic) | CLI and MCP | Payloads measured on lug static; g12 runtime and memory measured | Same result, budget, check ids and token targets; no validation retries |
| R3 | Modal job, 5 modes, on shipped lug and T10 synthetic | CLI and MCP | Modal run tokens and runtime measured; MCP refresh pending | Frequencies match, mode check evidence visible, token targets met |
| R4 | 3D thermal T10 job at 30k and 95k DOF | CLI and MCP | Thermal run tokens and runtime measured; default path currently fails | Verified with correct check evidence; default path succeeds; token targets met |
| R5 | New mesh job authoring without documentation loading | CLI plus skill and MCP | Not yet measured; scaffold proposed | Agent writes a valid job that passes validate with no guessed field or set names |
| R6 | Failure recovery: non-SI units, unknown set, underconstrained modal, nonconvergent CG | CLI and MCP | Error payload measured (206 B, 54 tokens); exit codes measured for failure cases | Correct refusal, exit code and next action; no verified claim; bounded retries |

### Confirmed token targets and gates

Targets confirmed for P0 are: end-to-end tokens per verified job reduced at least 40 percent from baseline without lower task success; `capabilities` default at or below 3,000 tokens; MCP `tools/list` at or below 3,000 tokens (recommended target 1,000 tokens after schema enrichment); `result --summary` at or below 1,000 tokens including verification and caveat evidence; default single responses bounded with detail explicitly opt-in; MCP run response equal to CLI run response tokens (single copy). Every gate must include a correctness assertion so token reduction cannot pass by hiding failures or evidence.

### CLI payload baseline

| Command | Bytes | o200k tokens | Notes |
|---|---:|---:|---|
| `version` | 57 | 20 |  |
| `capabilities` | 14,047 | 3,244 | Over the 3k target; 18 analyses, 15 planned; repeats tool schemas |
| `inspect` mesh | 443 | 146 | Compact and useful |
| `validate` job | 576 | 182 |  |
| `plan` job | 1,005 | 302 |  |
| `run` job, static | 30,932 | 8,085 | 64 percent of warm full workflow tokens |
| `run` job, CG static | 30,777 | 8,101 | Same shape, slightly different numbers |
| `run` job, modal | 22,316 | 5,777 | Mode frequencies and plots metadata |
| `run` job, thermal | 24,164 | 5,999 | Temperature and heat flux fields |
| `result --summary` | 1,306 | 503 | Omits verification, caveats, solver, resources |
| `result` full | 31,631 | 8,363 |  |
| `report` | 1,132 | 419 | Returns paths, not report text |
| usage error | 206 | 54 | Good error shape |

Document sizes an agent may load: `SKILL.md` 1,009 tokens, `docs/agent-usage.md` 3,332, `schema/job-v1.schema.json` 2,399, `schema/result-v1.schema.json` 1,156, `README.md` 1,867. `report.md` for the lug job is 4,272 tokens; pretty `result.json` 10,471; pretty `verification.json` 1,637.

### Run payload breakdown

| Field | Bytes | Tokens | Share of run tokens |
|---|---:|---:|---:|
| `explanation` | 17,617 | 4,471 | 55.3 percent |
| `verification` | 5,863 | 1,268 | 15.7 percent |
| `plots` | 4,022 | 1,200 | 14.8 percent |
| `reproducibility` | 1,489 | 523 | 6.5 percent |
| `mesh` | 395 | 134 | 1.7 percent |
| `outputs` | 394 | 105 | 1.3 percent |
| `results` | 379 | 143 | 1.8 percent |
| remaining keys | 1,294 | 241 | 3.0 percent |

Inside `explanation`, the verification copy is 1,168 tokens and the plots copy is 1,221 tokens, exactly duplicating top-level `verification` and `plots`. `next_steps` adds 367 tokens. The compact default `run` answer therefore pays about 5,800 tokens for narrative and duplicated evidence that is already on disk and reachable with one command.

### MCP payload baseline

| Tool | Response bytes | Tokens | Single-copy tokens | Duplicated |
|---|---:|---:|---:|---|
| `tools/list` | 3,895 | 854 |  | 8 tools |
| `inspect` | 1,049 | 332 | 146 | Yes, 2.27x |
| `validate` | 1,329 | 404 | 182 | Yes, 2.22x |
| `plan` | 2,245 | 648 | 302 | Yes, 2.15x |
| `run` | 64,265 | 16,435 | 8,090 | Yes, 2.03x |
| `result --summary` | 2,825 | 1,043 | 502 | Yes, 2.08x |
| `result` full | 65,707 | 16,992 | 8,367 | Yes, 2.03x |
| `report` | 2,431 | 880 | 422 | Yes, 2.09x |

`tool_call_response` puts the same JSON string in `content[0].text` and parses it again into `structuredContent` (`mcp.hpp:161-181`). Some hosts may display one copy and some both; the protocol cost is paid regardless. MCP also blocks the stdio loop during a call: a ping sent behind a 4.35-second T10 run received no response until the run returned. Killing the server mid-run left no published output directory, but left a hidden temp sibling `.mcp_cancel_run.tmp-<pid>`, contrary to the assumption that cancellation cleans everything (`README`/`mcp.hpp:227-231` claim no orphan process and no partial published directory; the latter holds for published output, not temp cleanup).

MCP input schemas currently derive only type and a generic description `"CLI flag --x"` (`registry.hpp:237-264`). There are no enums for profile, solver, preconditioner, integration or analysis; no defaults, minimums, maximums or examples. The job schema file has them, and `docs/agent-usage.md` has them, so an agent either loads 2,399 to 3,332 extra tokens or learns by errors. The tool descriptions are one-line command summaries, not task-level guidance.

### Workflow token totals

| Workflow | Calls | Bytes | o200k tokens |
|---|---:|---:|---:|
| CLI cold full | 7 | 49,441 | 12,881 |
| CLI warm full, no capabilities | 6 | 35,394 | 9,637 |
| CLI minimal inspect, run, summary | 3 | 32,681 | 8,734 |
| CLI run and summary | 2 | 32,238 | 8,588 |
| CLI run only | 1 | 30,932 | 8,085 |
| MCP cold full | 7 | 78,039 | 20,596 |
| MCP run only | 1 | 64,265 | 16,435 |
| MCP tools list | 1 | 3,895 | 854 |

Research and the LangChain CLI benchmark both report that task tokens grow faster than linearly with call count. Removing unnecessary round trips and shrinking the default payload matter more than trimming prose. In this baseline, the single `run` command is the dominant sink in both CLI and MCP.

### Top token sinks ranked with safe savings

1. **`run` full result by default: 8,085 tokens.** A concise `run` view containing status, verdict, analysis, results with extremes, `fields_hash`, solver summary, resources, verification summary (all mandatory check ids and statuses, failed check details with remedies, caveats), compact drift status and next action would be roughly 600 to 1,000 tokens. Keep the full `result.json` on disk and keep `result` for detail. Safe savings: 7,000 to 7,500 tokens per job, about 86 to 91 percent of run tokens, provided the concise view always shows verification status and failed check evidence.
2. **MCP duplicate copies.** One payload rather than two halves run tokens on MCP. Safe saving: about 8,300 tokens per MCP run. Verify host behavior before removing `structuredContent` or `content` text; a negotiated response mode or `structuredContent` only where supported may be needed.
3. **`capabilities` 3,244 tokens.** Reduce default to stable analyses, command and flag summary, exit and error codes, profiles, units and contract version; put planned families, full check and plot lists and tool schemas behind `--section` or `--all`. That should be roughly 500 to 900 tokens. Save about 2,300 tokens per cold session and every subagent. Its `tool_schemas` (825 tokens) duplicates `tools/list` and belongs only in the MCP surface or on request.
4. **`result --summary` missing evidence.** Current 503 tokens includes 278 tokens of verbose drift. Replace drift detail with status and a single line unless drift exists, and add verification summary (check ids and statuses, caveats), solver used and resources. Target at most 1,000 tokens while carrying everything needed to decide next action. This can replace the full `result` call for routine work, saving up to 8,363 tokens.
5. **Redundant validate and plan round trips.** `run` already validates and plans internally; `validate` and `plan` are valuable before the run but add calls. Offer a single `prepare` or `run --preflight` or make `validate`+`plan` one call, and return actionable validation errors from `run`. A minimal workflow of inspect, guided run, optional summary can be 2 calls instead of 7.
6. **Job authoring from documentation.** `SKILL.md` plus job schema plus agent usage is 6,740 tokens if all loaded. Add a scaffold response to `inspect` (job template with discovered sets, units and analysis choices) and enum/default/constraint metadata to MCP and capabilities. This cuts schema reading and failed attempts. Tool call errors already teach valid values; keep that and add candidate sets to scaffold output.
7. **Explanation duplication.** Remove verification and plots duplicates from `explanation` or reference them by section; `report.md` remains the human narrative. This alone removes about 2,400 tokens from full results and roughly 4,000 from the run payload.
8. **MCP verbose drift and absolute paths.** Compact drift in responses; detail on `--full` or when drift is detected. Save about 200 to 250 tokens in every result summary.

### Proposed lean agent contract

Additive changes within v1 where possible; avoid breaking existing scripts. A suggested target shape:

- `capabilities`: compact default under 3,000 tokens; add `--section` or `--all` for the current full view. Stable analyses, parameters with enums and defaults, exit codes, standard limits. No duplicate tool schemas.
- `run`: keep full result on disk and in `result.json`; add a concise response mode (for example `--summary` or `--response concise`) that is the recommended skill path. Must include verdict, mandatory check ids and statuses, failed check values/thresholds/remedies, caveats, solver path and iterations, resources, field hash, output paths, and next action. Never print a concise success without check evidence.
- `result`: default summary carries verification summary, caveats, solver, resources and drift status; `--full` or plain `result` keeps the full manifest. Keep summary under 1,000 tokens. `--fields` projection for larger queries is a natural next step.
- `inspect`: add optional scaffold output (`--scaffold` or `--job-template`) with available sets, coordinates, dimensions, units and placeholder analysis options. Keep inspect compact.
- Guided workflow: make `run` self-sufficient with validation and budget errors that name the fix; optionally add a single `prepare`/`--preflight` call that validates and plans together.
- MCP: thin projection of CLI. Real enums, defaults, constraints and examples in tool schemas; one payload copy; non-blocking long runs with run id, pollable status, progress and cancel; job scaffold tool; annotations for destructive operations such as overwrite. Keep tool count at 8 to 10 and gate additions by token budget.
- Token gates: measure bytes and tokens for every CLI and MCP response in CI; fail on unexpected growth beyond a threshold (for example 10 percent) and always run a correctness assertion alongside the budget assertion. Use o200k_base as proxy plus at least one chosen agent host model/harness.

Against the requested targets:

| Target | Current | Status | Proposed path |
|---|---|---|---|
| `capabilities` default at or below 3k tokens | 3,244 | Slightly over | Scoped default with stable analyses; planned families on demand |
| MCP `tools/list` at or below 3k tokens | 854 | Met | Add enums and defaults; still likely under 1.5k |
| `result --summary` at or below 1k tokens | 503 (incomplete) | Met in size, fails evidence sufficiency | Add check statuses, caveats, solver, compact drift; target 700 to 950 |
| End-to-end tokens reduced at least 40 percent without lower success | Baseline 9,637 warm, 12,881 cold | Not yet | Concise run plus richer summary and scoped capabilities should cut warm routine work to roughly 1,500 to 3,000 tokens |
| Default responses bounded, detail opt-in | Run 8,085 tokens | Not yet | Cap default response size and require explicit detail flag |

## 8. Research synthesis: agent tools, CLI, MCP and skill

Key findings from current literature and practice, with implications:

- Anthropic's engineering guidance ("Writing effective tools for agents", September 2025) recommends a few thoughtful tools that target high-value workflows, consolidating multi-step tasks into one call, filtering and paginating responses, defaulting to concise output with detail opt-in, using `response_format` style enums, and keeping tool responses restricted (Claude Code caps tool responses near 25,000 tokens by default). Its example shows a concise response at 72 tokens versus 206 detailed, about one third. Error messages should state the fix; tool schemas should remove ambiguity and enforce strict data models. Implication: CrucibleFEA's 12 commands should not all be required per task; `run` should be task-level and concise by default, with detail on demand. The 8 MCP tools are within good budget today, but every added tool or verbose schema has recurring turn cost.
- LangChain's "Building a CLI for coding agents" (December 2026) reports that token costs grow roughly with the square of call count: median 8k tokens for 1 to 4 calls, 27k for 5 to 8, 64k for 9 to 12, and 254k for 13 or more. Named task-level commands used 30 to 78 percent fewer tokens than raw API commands on debugging tasks. Successful changes included errors that name the fix, idempotent creates, predictable flags and one output shape, lean defaults, pagination consistency, and a generic escape hatch. Implication: collapse the routine 7-call CrucibleFEA workflow and make `run`, `validate` and `plan` predictable and self-sufficient. The current error hints are already aligned; the response shape and call count are not.
- Other tool-design benchmarks and practitioner measurements consistently report tool definition overhead and tool-selection degradation past roughly 20 active tools, and large token overheads for MCP servers versus CLIs when descriptions and round trips are not managed. They are directional, not universal; our own measurement is the relevant evidence for this repo: CLI run 8,085 tokens, MCP run 16,435 tokens, MCP tools/list 854 tokens. MCP's value is reach for shell-less clients, host-managed permissions, structured transport and runtime discovery, not token efficiency for shell-capable coding agents.
- MCP tool annotations help hosts disclose destructive or open-world behavior. CrucibleFEA's overwrite and output-directory writes should be annotated; read-only `capabilities`, `inspect`, `plan`, `result` should be marked read-only. This is cheap and improves host permission UX.
- Strong practice for solver CLIs: one output shape, stable exit codes, idempotent or explicitly confirmable destructive operations, byte-bounded output, actionable validation, progress and cancellation for long operations. CrucibleFEA already matches much of this. The gaps are concise default payloads, job scaffold, schema metadata, non-blocking MCP execution and cleanup of temp outputs on kill.

## 9. Architecture decisions

Three decisions are required: solver backend strategy, agent contract and orchestration shape, and language and integration boundary. Each lists options, tradeoffs and a recommendation.

### ADR-1: Solver backend and scaling strategy

Drivers: 200k DOF static, modal and thermal on workstations; deterministic verified results; 8 GB memory budget headroom; many jobs; MIT core and forkability; optional heavy backends allowed; no silent behavior changes.

| Option | Scalability | License and packaging | Determinism and threads | Forkability | Evidence |
|---|---|---|---|---|---|
| A. Stay on current stack and tune | CG measured at 217k T10 in 12 to 17 s, 2 GB; direct Eigen single-thread factor dominates and is slower than CG at 56k to 95k; modal and thermal limited by policy and estimator | MIT core, optional Eigen under MPL2, build already works | Structural path deterministic across threads; Eigen factor single-threaded; CG vector and preconditioner apply serial | Highest | T10 g10 measured 1090 MB at 56k, 2034 MB at 95k, factor 3.2 s and 10.8 s; IC(0) iterations 568/965 vs Block 1909/3126 |
| B. Improve iterative path and estimator in core | IC(0) faster than Block; parallel CSR sort and preconditioner apply; calibrated analysis-aware estimator; AMG or stronger preconditioner if industrial meshes need it | No new dependency; can later add optional hypre under MIT/Apache-2.0 but heavy | Must keep deterministic reductions and thread order; IC(0) apply currently serial and mutable | Highest | 217k T10 already within target; bottleneck is solve iterations and selection policy |
| C. Add optional CHOLMOD backend | Supernodal Cholesky with BLAS, better ordering controls, multi-RHS and symbolic reuse; faster than Eigen for direct cases | CHOLMOD core modules Check, Cholesky, Utility, Partition are LGPL-2.1-or-later; MatrixOps, Modify, Supernodal are GPL in current SuiteSparse license file; AMD/COLAMD are BSD-3-clause. Cannot bundle GPL modules into an MIT core without changing licensing; optional shared library or build flag needed with notices | Supernodal BLAS and OpenMP can change floating point; field hashes may vary with thread count unless ordering and threading are fixed or hashes are allowed to be thread-dependent (they are not today) | Good if optional; core stays lean | Not measured in this engagement; license facts from SuiteSparse LICENSE.txt |
| D. Add optional MUMPS backend | Multifrontal, parallel, out-of-core, multi-RHS, selected inverse, BLR in recent releases; strongest direct scaling path | CeCILL-C free software license; external Fortran/MPI/BLAS stack, heavier packaging; optional dynamic loading or build flag | Parallel factorization can affect bitwise determinism; needs fixed ordering and thread policy for auditability | Lower if mandatory; acceptable as optional | Not measured; official MUMPS site and license references |
| E. PARDISO or MKL | Strong performance on Intel, simpler packaging on Linux with oneAPI | Proprietary redistribution terms; MKL license not MIT-compatible for bundling; platform friction on Apple Silicon | Strong, but licensing and platform limit forkability | Poor as default; acceptable user-provided optional | Not measured |

Recommendation:

1. Keep the MIT C++ core and make no mandatory heavy backend.
2. Fix solver selection and the estimator first. Use an analysis-aware memory model, share one selector between `plan` and runtime, prefer IC(0) for CG in the measured 200k regime, and make auto choose by calibrated wall-time and memory cost, not memory fit alone. Report a conservative range rather than a single point estimate where fill is heuristic. Direct Eigen remains available for ill-conditioned or singular-prone systems.
3. Parallelize `to_csr` sort/merge and preconditioner apply within deterministic ordering, add cancellation checks inside direct factorization, modal iteration, thermal assembly and loader phases (or isolate non-interruptible factorization in a child process), expose phase timings and preconditioner setup time in result diagnostics, and add benchmarkable targets for modal and thermal paths. Measured targets already met on synthetic T10: 50k static well under 60 seconds; 200k static under 8 GB and 300 seconds. New targets: same for H8 and 3D thermal; plan memory error within 25 percent of measured for every selected path; thread scaling reported for the dominant phase.
4. After P0 fixes, define a solver workspace interface supporting multi-RHS and factor reuse and an optional backend plugin boundary (dynamic library or build option) with capability, version and determinism descriptors. Prototype CHOLMOD and MUMPS on ill-conditioned 3D cases. Do not bundle GPL modules and avoid static linking of LGPL modules into the MIT binary; a dynamically loaded optional module with notices keeps the default build clean. Choose by benchmark on industrial-like meshes, not synthetic cantilevers. If modal shift-invert or badly conditioned static becomes a bottleneck, prefer an optional MUMPS or CHOLMOD path over growing the core. Treat AMG (for example hypre, MIT/Apache-2.0) as optional later only if iterative robustness on distorted or high-contrast meshes fails targets. PARDISO remains user-supplied plugin only.
5. Preserve determinism: document a thread policy for `fields_hash`, pin ordering and reductions, include backend version and determinism class in provenance, and test hashes across thread counts for every new path. A backend that cannot be deterministic across threads must declare that limit rather than silently producing different hashes.

### ADR-2: Agent contract and orchestration shape

Drivers: minimal end-to-end tokens and calls; reliable decisions from evidence; shell-less clients; CLI-first direction; compatibility with v1.

| Option | Strengths | Costs | Fit |
|---|---|---|---|
| A. Keep current CLI plus full output default, thin MCP unchanged | No compatibility risk | 9,637 to 12,881 tokens warm; MCP 20,596 cold; 7 calls; duplicate MCP payload; 8.1k-token run | Not acceptable for industrial agent use |
| B. CLI-first lean contract with additively richer summary and optional concise modes | Keeps shell agents cheap; one contract; deterministic validation; backward compatible if additive; can cut workflow to 2 to 3 calls and 1.5k to 3.5k tokens | Requires response modes, schema metadata, scaffold, token CI, skill rewrite | Recommended |
| C. MCP-first or tool-per-command expansion | Structured discovery and permissions for shell-less hosts; good host integration | Tool definitions and round trips multiply cost; host-dependent behavior; blocking design stalls clients; duplicated payload doubles every response | Reject as primary; keep thin optional MCP |
| D. Single mega-tool with internal modes | Reduces tool count | Loses discoverability and schema clarity; risk of opaque modes and poor errors | Not preferred; a task-level `run` and `prepare` is enough |

Recommendation: Option B, CLI-first, thin MCP, additive and versioned changes.

- Define a compact `capabilities` default and section flags. Remove duplicate `tool_schemas` from the default; generate MCP tool lists from the same registry structure.
- Add a concise summary-first response for `run` that always includes status, verdict, key results, mandatory check ids with values, thresholds and statuses, failed check remedies, caveats, solver, resources, artifact paths and `fields_hash`. Keep the full manifest in `result.json` and in `result --full`. Make the concise mode the documented skill path immediately. Flipping the CLI default to concise is a compatibility decision: either do it with a clearly announced CLI major version, or add it behind an opt-in flag plus skill and evaluate transcript success before changing default. Do not drop checks or caveats from the concise view.
- Remove duplicated verification and plots from `explanation`, or mark them artifact-only, so the full manifest is also leaner.
- Extend `result --summary` to carry verification summary, caveats, solver, resources and compact drift under 1,000 tokens. Add field projection (for example JSON Pointer or named sections) and `--full` detail.
- Add schema enums, defaults, constraints and examples to MCP and capabilities; add `inspect --scaffold` and schema introspection so agents do not need to read the job schema to author a valid first job.
- Keep MCP tool count small (8 to 10). Negotiate or configure a single payload copy instead of `content[].text` plus `structuredContent` after testing host behavior. Add non-blocking run with a run ID, status poll, deterministic progress events (JSONL or atomic status file) and cancel for shell-less hosts. Clean hidden temp directories on signal or cancellation where feasible; document SIGKILL limitation.
- Add a token and payload regression gate in CI with o200k_base plus one chosen host model/harness, snapshot-test response sizes, and assert correctness in the same job matrix.

### ADR-3: Language and integration boundary

Drivers: performance, validity, maintainability, ecosystem, packaging, migration risk, agent token leverage, MIT and forkability.

| Criterion | Stay C++20 (current) | Full Rust rewrite | Hybrid (C++ solver core with Rust CLI/SDK or new components) |
|---|---|---|---|
| Numerical ecosystem | Eigen, OpenMP, BLAS/LAPACK, optional SuiteSparse and MUMPS bindings mature | faer 2601 is MIT and supports dense and sparse structures, but mature parallel sparse direct and AMG stacks remain C/Fortran; Rust crates often bind SuiteSparse | Keeps mature C++ solver stack; Rust can handle CLI, skill-facing tooling or SDK without risking solver |
| Performance | Measured 200k T10 static in 12 to 17 s; direct factorization single-thread | Likely comparable for new code, uncertain for sparse direct and OpenMP style parallelism; requires benchmark rebuild | Low risk; can optimize hot loops in C++ and adopt Rust where it helps safety |
| Validity and test preservation | 104 tests, deterministic invariants already verified | Full revalidation and rewrite of all element, solver, verification and report logic; high regression risk | Incremental; existing tests remain |
| Agent token leverage | Interface and payload design drive token cost, not language | No inherent token advantage; same CLI/skill choices apply | No inherent advantage unless Rust speeds tooling development |
| Maintainability and safety | Header-heavy, large files, global mutable state in `fea_types.hpp:18-30`, `81-84`, single maintainer | Memory safety and enums are attractive; borrow model adds friction for mesh and matrix algorithms; crates and FFI complexity | Can isolate unsafe legacy and new tooling, but adds two toolchains and build/packaging complexity |
| Packaging and forkability | CMake install/export works; users can fork single repo | New MSRV and cargo toolchain; FFI to BLAS, OpenMP, Eigen successors; possible binary size and distribution changes | More complex builds and CI for two languages |
| Migration cost and risk | Zero | Months; delays P0 correctness, V&V and token work; likely unresolved numerical regressions | Moderate ongoing complexity |

Recommendation: stay C++20 for the kernel and contract now. Do not pursue a Rust rewrite in this roadmap. Invest in modular boundaries and add a small versioned C application binary interface (`crucible_c.h` style) exposing inspect, validate, plan, run, result and cancel as the low-cost seam for future Python bindings or a Rust orchestration layer after globals are removed. Put the stable CLI JSON contract first. Revisit Rust only if a concrete maintainability, embedding safety or Windows delivery need remains after P0 and P1 and a measured prototype shows benefit. A hybrid is acceptable for new peripheral tools, not as a reason to replace the solver core.

## 10. Roadmap

Ordering principle: correctness and contract truth first, then the lean agent contract and V&V foundation, then scale and robustness, then breadth. Effort is relative for one maintainer with agent support. Every item preserves fail-closed verification, solver-owned thresholds, atomic output, MIT core and v1 compatibility unless an ADR and version bump are stated.

### P0: Make the wedge trustworthy and lean (first 90 days)

| ID | Item and user story | Measured problem | Change and files | Exit criteria and metric | Effort, risk, compatibility |
|---|---|---|---|---|---|
| P0-1 | H8 contract works: engineer can run any supported element | H8 g20/g25/g32 segfault in `stress_element_centroid` (`cli_run.hpp:457-498`) | Add H8 branch and bounds; add H8 static contract test; add explicit tests that H8 modal and thermal are rejected by validation with a clear message; files `cli_run.hpp`, `job.hpp`, tests | H8 static job reaches verified and writes result; contract tests fail before fix; no crash on any supported element; unsupported H8 analyses fail validation cleanly | S. Low risk; additive behavior; no schema bump |
| P0-2 | Deterministic thermal 2D: same job and fields hash for any thread count | 8-thread repeats gave different hashes (`thermal.hpp:188-216`, `sparse.hpp:91-138`) | Ordered per-thread merge or deterministic sort by element index; fix duplicate summation order; regression test 1 vs 8 threads; file `thermal.hpp`, `sparse.hpp`, tests | Identical `fields_hash` across 1, 2, 4, 8 threads over at least 3 repeats for Q4 thermal, and for static T10 regression; document expected hash change | S. Low risk; output hash changes once, note in CHANGELOG; no schema bump |
| P0-3 | 2D thermal verification matches physical load: valid low-load jobs verify | 10 W job fails equilibrium 0.0242; 1e6 W passes | Use elimination for 2D thermal Dirichlet or compute metrics on free DOF system; normalize equilibrium and residual sensibly; files `thermal.hpp`, `verification.hpp`, tests | 10 W and 1e6 W both verify with equilibrium residual below 1e-6 and linear residual below 1e-10; test added | S/M. Medium; verification output may change; no schema bump; ADR if residual definition changes |
| P0-4 | Plan and runtime agree and choose sensible solver/preconditioner | Plan says IC(0) while runtime uses Block Jacobi; thermal 3D default fails; 2D eigen uses dense | Single shared selector and analysis-aware estimator: thermal DOF model, 2D thermal eigen routing or explicit rejection, shared preconditioner selection; files `job.hpp`, `resource_estimate.hpp`, `fea.hpp`, `cli_run.hpp`, `thermal.hpp`, `thermal_3d.hpp` | T10 g12 thermal default verifies under 3 seconds and under 300 MB; plan preconditioner equals used; auto selection prefers measured faster path where both fit; 2D eigen uses sparse LDLT above 500 nodes or fails with clear message | M. Medium; output changes but schema additive; no bump |
| P0-5 | Nonconvergence has one fail-closed contract | CG nonconvergence exits 6 with 455-byte error and no verification; mandatory check unreachable | Decide preferred contract: build failed verification bundle with `solver_convergence` failed, exit 8, no fields; or reword registry and docs to exit 6. Preferred is verification failure; ADR; files `cli_run.hpp`, `verification.hpp`, `registry.hpp`, docs, tests | Nonconverged CG static and thermal return exit 8 with verification.json and explanation, or documented contract with tests; no unreachable mandatory check in registry | S/M. Medium; contract decision; ADR; additive fields if exit 8 path keeps schema compatible |
| P0-6 | Truthful defaults and diagnostics | `T_inf` defaults 0 K; zero-load verified; modal reports zero iterations/time and no convergence flag; rigid-body modes slow | Require `T_inf` when `h > 0` (or mandatory caveat in v1) and remove no-op check; add zero-load caveat; modal true iterations/converged/solve time; explicit zero-frequency check; files `job.hpp`, `dynamics.hpp`, `cli_run.hpp`, `registry.hpp`, tests | Convection job without `T_inf` is rejected with hint or caveated; underconstrained modal fails fast with named rigid-body check; zero-load job is `usable_with_caveats`; modal result reports iterations and time | S. Medium if validation becomes stricter; decide v1 caveat versus v2 error; new check is tightening and needs pack version bump |
| P0-7 | Lean agent contract: agent completes a study in bounded tokens and calls | Run 8,085 tokens; warm workflow 9,637; capabilities 3,244; MCP run 16,435 duplicate; summary lacks checks/caveats | Add concise `run` response with full evidence summary and make it the skill path; extend `result --summary` with verification summary, caveats, solver, resources, compact drift; scoped `capabilities` and remove duplicate `tool_schemas`; schema enums/defaults/examples; MCP single payload after host test; scaffold from inspect; token gate CI; remove explanation duplication of verification and plots; files `cli_run.hpp`, `explanation.hpp`, `registry.hpp`, `mcp.hpp`, `job.hpp`, `SKILL.md`, docs, tests, scripts | `capabilities` <=3k tokens; concise `run` <=2.5k; `result --summary` <=1k including failed check and caveat evidence; MCP run equals CLI run tokens; warm workflow <=5.8k or better (stretch 3.5k via targeted commands); CI fails on regression; correctness assertions pass | M. Low to medium; additive CLI flags and output; full output preserved in result.json; no schema bump; MCP host compatibility test required; flipping default response needs compatibility decision |
| P0-8 | V&V foundation and acceptance: engineer can sign a check | Acceptance is descriptive only; `vv_pack` strings only; no benchmark library or convergence command; dormant GCI untrustworthy; CMake installs every header under `src/` (`CMakeLists.txt:159-160`) including untested ones | Add versioned scope registry, acceptance criteria and `check` command returning pass/fail/unknown with margin and source, benchmark library with expected values/tolerances (analytical, manufactured, patch, modal, thermal), working convergence/GCI command or explicit rejection, `vv_manifest.json` pack and hashes; remove or quarantine `adaptivity.hpp`, `convergence.hpp`, `interface_3d.hpp` from the installed surface; add reaction force and stress sanity checks; files new modules plus `registry.hpp`, `job.hpp`, `verification.hpp`, `explanation.hpp`, CMakeLists, schema, tests | A signing job accepts criteria and returns deterministic `check` outcome; missing criteria never pass; pack manifest reproduces from result alone; benchmark library covers static, modal, thermal, 2D/3D, singular and unit cases; README and docs state validated scope; injected solver error is caught by a benchmark; no untested header installed as product API | L. Large; schema additive with new optional fields; likely vv pack version bump; ADR for new checks and acceptance policy; no break to existing jobs |
| P0-9 | Declared units with audit trail: consultancy works in mm and MPa without silent conversion | SI only; `units` rejects non-SI; agents convert by hand | Accept a small explicit unit system set (for example SI and mm-t-s with MPa), convert mesh coordinates, material, loads and BCs coherently, record original and converted values and unit system in reproducibility and explanation, reject mixed or ambiguous units; files `job.hpp`, `schema/job-v1.schema.json`, `explanation.hpp`, tests | Equivalent SI and mm-t-s jobs produce matching engineering results and fields hash within tolerance; provenance records both; ambiguous or unsupported definitions fail validation; SI remains default | M/L. Medium to large; additive schema fields; requires schema docs and tests; ADR or schema minor decision; no breaking of SI jobs |

Quick wins in P0-1 to P0-7 can ship within days to a few weeks and remove the trust blockers. P0-8 and P0-9 are structural and should be sequenced after P0-1 to P0-6 so V&V and unit work builds on deterministic, correct paths. P0 items mainly improve validity and trust; P0-7 improves token use; P1 items mainly improve performance, robustness and maintainability; P2 items add breadth only after wedge fundamentals are proven.

### P1: Industrial depth without hurting the lean core (months 3 to 9)

P1 items map to user stories: performance and scaling serve the consulting engineer who needs a verified result cheaply; robustness and portability serve the firm owner; V&V and provenance serve the signing engineer and reviewer; the C ABI and Python wrapper serve the integrator.

| ID | Item | Depends on | Exit criteria | Effort, compatibility |
|---|---|---|---|---|
| P1-1 | Recalibrate and harden estimator; report a range where fill is heuristic; preflight before full mesh load; caps on Gmsh and JSON input; fuzz and hostile input tests; include actual RSS after report rendering in result | P0-4, P0-8 | Estimate within 25 percent (or documented conservative factor with range) for all selected solver paths and analyses; malformed and huge headers rejected quickly with typed errors; fuzz corpus clean | M. No schema break; error taxonomy documented |
| P1-2 | Solver performance: parallel deterministic CSR compression, vector ops, preconditioner apply; IC(0) default in measured range; cancellation checks in direct, modal and thermal phases; phase timings and convergence reason in result; benchmark suite in CI at 100k to 200k | P0-4, P1-1 | 217k T10 static under 13 seconds and 2 GB default or documented target; H8 200k verified; dominant phase thread scaling measured and reported; hashes identical across threads; diagnostics show phase timing, preconditioner setup and actual peak RSS | M/L. Output values may change due to preconditioner policy; pack version bump; no schema break |
| P1-3 | Modal scaling and validated limits: subspace improvements, diagnostics, explicit plan cap or shift-invert path; rigid-body and orthogonality checks | P1-1 | Modal at 100k to 200k verifies in budget or plan rejects with reason; underconstrained modal fails fast with named check; iterations, convergence, time, residual history exposed | M. New tightening checks, pack version bump |
| P1-4 | Optional direct backend interface (CHOLMOD and/or MUMPS) as opt-in shared plugin or build-time backend; solver workspace interface with multi-RHS and factor reuse; benchmark on ill-conditioned industrial-like meshes; deterministic thread policy and determinism class documented | P1-2, P0-8 | Core builds without backend; with backend, selected benchmark improves and remains deterministic under declared thread policy; license notices and packaging documented; multi-RHS and factor reuse tested for modal or load cases | L. Capability additive; no mandatory dependency; ADR |
| P1-5 | Provenance portability and artifact weight: relative paths with dual-read, relocation tests, compressed PNG and smaller HTML, pack archive option | P0-7, P0-8 | Relocated run reports no false drift; lug report.html much smaller (target under 3 MB); pack manifest hashes validate | S/M. Additive provenance fields or v2 with dual-read; ADR |
| P1-6 | Versioned C ABI seam and Python wrapper: expose inspect, validate, plan, run, result and cancel; thin Python package over CLI first, optional wheel over C ABI after globals removed; typed result parsing; example batch studies; no duplicate validation logic | P0-7, P1-5, P1-7 | C ABI has a version check and deterministic tests; wrapper passes same reference jobs and error cases; no new validation rules in wrapper; documented install; globals absent from contract path before in-process binding | M. Optional extra; MIT compatible; ABI additive |
| P1-7 | Maintainability: split oversized headers (`cli_run.hpp`, `job.hpp`, `explanation.hpp`, `plots.hpp`), reduce global mutable state in `fea_types.hpp`, align schema, docs and registry drift checks, expand tests for contract and token budgets | P0-7 | Module boundaries documented; global state removed from contract path; registry and schema docs have automated consistency tests; CI covers both compilers | M/L. No behavior break; architecture doc update |

### P2: Breadth and scale expansion (months 9 to 12, demand driven)

| ID | Item | Guardrail |
|---|---|---|
| P2-1 | Promote nonlinear, contact, transient dynamics, buckling, plasticity, adaptivity or thermoelasticity | One capability at a time, each behind experimental opt-in with a validated pack, verification checks, benchmark library and tests; no promotion before P0/P1 wedge fundamentals |
| P2-2 | Materials library with provenance, parameter sweeps, load-case batching and multi-RHS or factor reuse | Requires P1 backend and V&V; keep optional and auditable |
| P2-3 | Optional HTTP or hosted service, Windows support decision, GPU or cloud paths | Only with measured demand; Windows is an ADR and CI expansion; no accidental telemetry; offline core remains |
| P2-4 | 1M plus DOF, GPU, WASM | Out of current cycle except architecture path notes; revisit only if the wedge scales and benchmarks justify it |

### What not to do

- Do not rewrite in Rust or benchmark languages as a detour before the P0 defects and V&V foundation are fixed.
- Do not add nonlinear, contact, transient, buckling, plasticity or adaptive refinement to the default surface before a V&V pack and acceptance checks exist.
- Do not bundle GPL or LGPL modules into the MIT core without a licensing decision; keep optional backends external.
- Do not reduce tokens by hiding verification check ids, statuses, caveats, exit codes, verdict or field hashes.
- Do not add tool count or verbose schemas to MCP without measuring per-turn token cost.
- Do not promote planned analyses in the default `capabilities` payload; separate stable from planned.

## 11. Open questions and /plan inputs

### Stakeholder decisions

1. **Nonconvergence contract.** Prefer verification failure exit 8 with failed `solver_convergence` check and verification bundle, or keep exit 6 and rewrite registry, README, SKILL and docs to match? Recommendation: exit 8 with verification evidence.
2. **Convection `T_inf`.** Require it now for `h > 0` (stricter validation, breaks old jobs missing it) or add mandatory caveat in v1 and hard error in v2? Recommendation: require now with clear hint, document in CHANGELOG.
3. **Optional direct backend.** CHOLMOD (LGPL modules only, shared/optional), MUMPS (CeCILL-C, heavier), both, or none until measurements on industrial-like meshes demand it? Recommendation: none bundled; design interface and prototype after P1 performance work.
4. **Python boundary.** CLI wrapper first, direct library binding via ABI later, or skip Python until demand? Recommendation: thin CLI wrapper after token contract and provenance, then measure.
5. **Windows support.** Is Windows required in the 12-month window or is macOS and Linux workstation scope acceptable? Batch and paths are POSIX-oriented; Windows needs CI, process handling and path tests.
6. **Agent harness and token model.** Which model and harness must pass token gates? Is o200k_base an acceptable proxy for CI plus a periodic live harness? Recommendation: proxy in CI, one live harness for release checks.
7. **Acceptance source.** Does the signing engineer need a specific client or code limit source recorded in the pack, or is a criteria file authored per job sufficient? Recommendation: criteria file with source field, default from pack citations.
8. **Deliverable shape.** Is sign-off the run directory or an immutable V&V pack archive? Recommendation: both, with the pack archive containing the run directory and manifest.
9. **Validation corpus.** Can redacted internal models be included later, or only analytical, manufactured and synthetic cases? No client data was used in this review.
10. **Dormant headers.** Delete `adaptivity.hpp`, `convergence.hpp`, `interface_3d.hpp` or quarantine them outside the public include set? Recommendation: remove from installed surface until tested and correct.
11. **Determinism policy across threads.** Keep bitwise identical `fields_hash` for all thread counts as an invariant, or define a declared thread policy? Recommendation: keep identical hashes across thread counts as the default invariant.
12. **Modal target.** Invest in modal shift-invert and large modal benchmarks or declare a validated modal DOF cap in the pack? Recommendation: declare a cap first, then add shift-invert with V&V benchmarks.
13. **Default response breaking change.** Is a concise summary allowed as the default `run` stdout in a CLI major version, or must full output remain default for existing automations while the skill opts into concise mode? Recommendation: concise default for the agent-facing major version, full manifest always on disk and in `result --full`.
14. **C ABI scope.** Is a versioned C ABI seam worth building in the next 12 months for Python or embedding, or only after a concrete consumer asks? Recommendation: define the ABI only when a consumer is scheduled; keep CLI contract primary.
15. **Plan estimate shape.** Is a conservative range with measured assumptions acceptable in plan output alongside a point estimate, or must a single number remain authoritative? Recommendation: report range and recommended path when fill is heuristic.

### Follow-up for `/plan`

The P0 and P1 tables above are already work-item sized. A `/plan` pass should turn each P0 item into tasks with tests first (failure reproduction before fix), files touched, acceptance commands and CI updates. Suggested first plan slice: P0-1 to P0-6 correctness fixes plus regression tests; second slice: P0-7 token contract with baseline assertions in CI; third slice: P0-8 V&V pack and P0-9 units; fourth slice: P1-1 to P1-3 estimator, solver and modal scaling.

## Appendix A: Benchmark protocol, raw measurements and reproducibility

### Protocol

- Hardware: Apple M5, 10 hardware threads, 16 GB RAM, macOS 26.5.2, Release build with Eigen.
- Synthetic meshes generated by disposable Python script: structured hex grid with nx=4*n1, ny=n1, nz=n1//2, L=1.0, H=0.25, W=0.10 m; each hex split into 6 tetrahedra using the same Freudenthal order as `mesh::hex_to_tet`, mid-edge nodes deduplicated for T10; Gmsh v4.1 ASCII files written for H8 and T10; 2D Q4 mesh JSON for thermal.
- T10 node counts: g8 9,945 nodes, 6,144 elements, 29,835 DOF; g10 18,711 nodes, 12,000 elements, 56,133 DOF; g12 31,525 nodes, 20,736 elements, 94,575 DOF; g14 49,155 nodes, 32,928 elements, 147,465 DOF; g16 72,369 nodes, 49,152 elements, 217,107 DOF.
- H8 node counts: g10 2,706 nodes, 2,000 elements, 8,118 DOF; g16 9,945 nodes, 8,192 elements, 29,835 DOF; g20 18,711 nodes, 16,000 elements, 56,133 DOF; g25 34,138 nodes, 30,000 elements, 102,414 DOF; g32 72,369 nodes, 65,536 elements, 217,107 DOF.
- Boundary conditions: constraint on x=0 face (all components); force on top edge at x=L, y=H, z total -1000 N distributed over nodes. Material E=200 GPa, nu=0.3, rho=7800, thickness 0.01. Modal uses same constraints, 5 modes. Thermal 3D uses temperature 300 K on x=0 and volumetric heat source 1e5 W/m3. Thermal 2D uses temperature 300 K on x=0 and nodal heat flux on x=L (10 W default, 1e6 W large-flux variant).
- Runner: Python `subprocess` with `/usr/bin/time -l` for per-process peak RSS (bytes to MiB), polling RSS, per-case wall and memory caps, internal `--timeout-s` where noted. Phase harness compiled with the same include flags and `build/libcrucible_fea.a`, timing load, validate, plan, assemble, RHS, COO to CSR, BC elimination, preconditioner setup, factorization or solve, and postprocess.
- Token runner: `tiktoken` 0.14.0 `o200k_base`, CLI stdout bytes and live MCP stdio JSON-RPC responses, including duplicate fields.

### Raw measurement records

All measurement records are in the disposable scratch directory `/private/var/folders/g8/ljmpg71538qc912yf7295l_80000gn/T/opencode/crucible-review`:

- `measured_summary.json`: consolidated rows for every run (wall, RSS, estimate, verdict, solver, iterations, hashes).
- `batch1_results.json` to `batch5_results.json`, `plan_results.json`, `phase_harness.cpp`, `gen_meshes.py`, `bench.py`, `token_measure.py`, `token_results.json`, `batch_manifest.json`, `batch_out.jsonl`.
- `runs/<case>/result.json`, `verification.json`, `logs/solver.log` for details.
- `evidence_brief.md`: condensed evidence pack sent to the specialist reviewers.

These scripts and temporary meshes are disposable analysis artifacts, not part of the product. The review doc embeds the runnable protocol so follow-up can recreate measurements.

### Not measured

- 200k DOF H8: blocked by the H8 contract segfault.
- 200k DOF modal: plan rejected or requires direct factorization above estimated budget; 56k measured only.
- 200k DOF thermal 3D: 95k measured only; default path failed and max Eigen passed.
- Industrial CAD-quality meshes, poor aspect ratio, high stiffness contrast, near-incompressible materials, singular or near-singular systems at scale, repeated eigenfrequencies, mixed material T10 at scale.
- Live agent harness end-to-end transcript tokens on a specific model; only deterministic payload token counts and reference workflow sums were measured.
- Multi-RHS, symbolic reuse, optional backends and Python integration.

## Appendix B: Evidence map

| Area | Primary evidence |
|---|---|
| Registry and contract | `src/registry.hpp:15-20`, `61-171`, `198-229`, `237-394`; `tests/fea_test.cpp:3158-3193` |
| Job parse and validation | `src/job.hpp:274-573`, `741-1062`, `1147-1284`; schema files |
| Mesh loading | `src/crucible_fea.cpp:309-561`; `src/mesh.hpp:707-913`, `988-1151`; `src/json.hpp:343-423` |
| Assembly and solve | `src/fea.hpp:27-260`, `376-409`, `462-641`; `src/sparse.hpp:24-138` |
| Iterative and direct solvers | `src/solver.hpp:20-187`, `189-210`; `src/preconditioners.hpp:26-491`; `src/crucible_fea.cpp:30-152` |
| Runtime safety and batch | `src/runtime.hpp:66-297`; `src/cli_run.hpp:103-141`, `522-1214`, `1334-1747` |
| Verification | `src/verification.hpp:18-22`, `177-220`, `231-368`, `445-787`; `tests/fea_test.cpp:3247-3423` |
| Modal | `src/dynamics.hpp:49-237`, `539-921`; `src/cli_run.hpp:779-828`; `tests/fea_test.cpp:1523-1600`, `2306-2390` |
| Thermal | `src/thermal.hpp:61-395`; `src/thermal_3d.hpp:61-377`; `src/cli_run.hpp:829-992`; `tests/fea_test.cpp:1601-1871`, `2162-2200`, `2391-2465`, `2651-2702` |
| Explanation, plots, report | `src/explanation.hpp:86-430`, `457-930`; `src/plots.hpp:517-1080`; `src/png.hpp:14`, `230-350` |
| MCP | `src/mcp.hpp:38-49`, `104-181`, `183-288`; `tests/fea_test.cpp:3576-3595` |
| Resource estimator | `src/resource_estimate.hpp:22-166`; `tests/fea_test.cpp:2862-2888` |
| Planned and dormant physics | `src/contact.hpp`, `src/nonlinear.hpp`, `src/buckling.hpp`, `src/plasticity.hpp`, `src/adaptivity.hpp`, `src/convergence.hpp`, `src/interface_3d.hpp`; test lines listed in Section 6 |
| CI and docs | `.github/workflows/ci.yml:1-52`; `README.md`; `SKILL.md`; `docs/agent-usage.md`; `schema/*.json` |
| Token and payload baseline | scratch `token_results.json`, `cli_*.txt`, `mcp_*.txt`; protocol in Section 7 and Appendix A |

## Appendix C: Research references

- Anthropic, "Writing effective tools for agents", September 2025: https://www.anthropic.com/engineering/writing-tools-for-agents
- LangChain, "Building a CLI for coding agents", December 2026: https://blog.langchain.com/building-a-cli-for-coding-agents/
- Model Context Protocol, tools specification and annotations: https://modelcontextprotocol.io/specification/2025-06-18/server/tools
- SuiteSparse license file: https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/stable/LICENSE.txt (CHOLMOD core modules and reordering license facts)
- MUMPS solver features and license references: https://mumps-solver.org/ and https://spdx.org/licenses/CECILL-C.html
- hypre license (MIT or Apache-2.0): https://github.com/hypre-space/hypre (README and LICENSE-MIT/LICENSE-APACHE)
- faer Rust linear algebra (MIT): https://crates.io/crates/faer and https://docs.rs/faer/latest/faer/sparse/
- PETSc license (BSD-2-Clause) for AMG/PETSc option context: https://github.com/PETSc/petsc
- Directional CLI versus MCP token observations and tool count discussions were used only as supporting context; the repo measurements above are the primary evidence for recommendations.
