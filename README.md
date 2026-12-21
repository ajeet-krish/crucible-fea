# CrucibleFEA

**Agent-first C++20 finite element solver for structural, thermal, thermoelastic, buckling, plasticity, and contact mechanics, with built-in verification and one-way FSI/CHT coupling.**

CrucibleFEA (`crucible`, 2.0 MB release binary) is a deterministic, fail-closed FEA solver built for solo engineers, hardware startups, and AI coding agents. Every simulation follows a strict `validate -> plan -> run --approve <plan_hash> -> report` pipeline: stdout emits compact JSON, logs stay on disk, mandatory physics checks fail closed with exit code `8`, and self-contained HTML reports + zero-dependency PNG plots render out of the box.

---

## How the Full Physics Stack Works Together

CrucibleFEA pairs with [`anvil-mesh`](../anvil-mesh) (CAD-to-mesh) and [`vortex-cfd`](../vortex-cfd) (CFD/CHT) through the shared `sim-contract-v2` CLI contract and the neutral `fsi-cht-exchange-v1` surface bundle:

```mermaid
flowchart TB
    CAD["CAD Geometry (.step / .brep / .iges)"] --> ANVIL_INSP["anvil geometry inspect (units, surfaces, confirmations_needed)"]
    ANVIL_INSP --> ANVIL_PLAN["anvil plan -> mesh generate --approve"]
    ANVIL_PLAN -->|"MSH 4.1 T10 (solid)"| CRUCIBLE_INSP["crucible inspect (verify T10 & physical sets)"]
    ANVIL_PLAN -->|"MSH 2.2 / .su2 (fluid)"| VORTEX_CHK["vortex check -> plan -> run --approve"]
    CAD -->|"Vortex Box3D / STL"| VORTEX_CHK
    VORTEX_CHK -->|"cht / steady / rans / lbm"| VORTEX_EXP["vortex export-surface --surface wall"]
    VORTEX_EXP -->|"fsi-cht-exchange-v1 (manifest.json + fields_hash)"| MAPPER["surface_exchange.hpp (k-NN IDW + SpatialGrid)"]
    CRUCIBLE_INSP --> CRUCIBLE_VAL["crucible validate (schema, BCs, max_distance_m)"]
    MAPPER --> CRUCIBLE_VAL
    CRUCIBLE_VAL --> CRUCIBLE_PLAN["crucible plan (memory/time budget, assumptions, plan_hash)"]
    CRUCIBLE_PLAN -->|"Human confirms confirmations_needed"| CRUCIBLE_RUN["crucible run --approve <plan_hash>"]
    CRUCIBLE_RUN -->|"Pass"| REPORT["report.html + PNG plots + result.json + vv_manifest.json (exit 0)"]
    CRUCIBLE_RUN -->|"Mandatory check fails"| FAIL8["Fail-closed exit 8 (verification_failed, no verified claim)"]
```

---

## 60-Second Quickstart Demo

### 1. Build from source (macOS Apple Silicon or Linux)

```sh
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

Or install the Python wrapper / CLI:

```sh
pip install crucible-fea
# or: brew install ajeet-krish/tap/crucible-fea
```

### 2. Run a verified structural FEA job (with mandatory approval gate)

```sh
# 1. Inspect the 3D T10 mesh and physical groups
./build/crucible inspect examples/meshes/lug_bracket.msh

# 2. Validate job schema, units, and boundary conditions
./build/crucible validate examples/jobs/lug_static.json

# 3. Generate plan_hash, resource estimate, and confirmations_needed
./build/crucible plan examples/jobs/lug_static.json

# 4. Execute with the exact plan_hash from step 3
./build/crucible run examples/jobs/lug_static.json --approve <plan_hash> --summary

# 5. Render deterministic report.md, report.html, and PNG plots
./build/crucible report examples/jobs/runs/lug_static
```

Repeat `run` with the same `--approve <plan_hash>` and unchanged inputs returns `"reused": true` without recomputing.

---

## Live End-to-End Capstone Demo (CAD -> Mesh -> CFD/CHT -> FEA)

Run the full cross-solver pipeline chaining `gmsh` -> `anvil` -> `vortex` -> `crucible` on a 3D air-cooled aluminum heatsink block (`0.08 x 0.04 x 0.04` m):

```sh
python3 scripts/run_capstone_cht_fsi.py --mode all \
  --anvil-bin /Users/ajeet/Projects/Tools/anvil-mesh/target/release/anvil \
  --vortex-bin /Users/ajeet/Projects/Tools/vortex-cfd/target/release/vortex \
  --crucible-bin ./build/crucible
```

**Observed live end-to-end results (Apple Silicon, Release binaries):**

| Pipeline | Coupling Fields (`fsi-cht-exchange-v1`) | Verdict | Measured FEA Metrics |
| :--- | :--- | :--- | :--- |
| **CHT + Thermoelasticity** (`vortex cht` -> `crucible thermoelastic`) | `htc_w_m2k`, `t_ref_k`, `temperature_k`, `heat_flux_w_m2` | `verified` (exit `0`) | `min_temperature_k`: `352.76 K`, `max_temperature_k`: `353.15 K`, `max_displacement_m`: `7.89e-5 m`, `max_von_mises_pa`: `180.38 MPa` |
| **One-Way FSI** (`vortex steady` -> `crucible static`) | `pressure_pa`, `traction_pa` (mapped within `15 mm`) | `verified` (exit `0`) | `max_displacement_m`: `2.56e-15 m`, `max_von_mises_pa`: `4.57e-3 Pa` |

![End-to-End CHT and Thermoelasticity Demo](docs/assets/capstone_cht_thermoelastic.png)

![One-Way FSI Surface Exchange Demo](docs/assets/capstone_fsi_static.png)

Or couple any pre-exported `fsi-cht-exchange-v1` bundle directly with `scripts/couple_fsi_cht.py`:

```sh
python3 scripts/couple_fsi_cht.py \
  --exchange examples/fsi_cht/aero_pressure_bundle \
  --fea-job examples/fsi_cht/lug_fsi_job.json \
  --crucible-bin ./build/crucible --approve
```

---

## Solver Capabilities & Verification Benchmarks (`crucible vv --run`)

All 7 stable analysis families are backed by solver-owned mandatory checks (residual, equilibrium, reaction balance, energy balance, stress sanity, solver convergence) and built-in analytical V&V benchmarks:

```sh
./build/crucible vv --run
```

| Benchmark ID | Analysis | Metric | Measured Error / Value | Tolerance |
| :--- | :--- | :--- | :--- | :--- |
| `static_q4_patch_constant_strain` | `static` | `max_relative_sigma_xx_error` | `2.05%` | `5.0%` |
| `static_t10_cantilever_bending` | `static` (3D T10) | `relative_tip_deflection_error` | `0.133%` | `5.0%` |
| `modal_q4_slender_cantilever` | `modal` | `relative_first_frequency_error` | `1.28%` | `10.0%` |
| `thermal_q4_linear_gradient` | `thermal` | `max_abs_temperature_error_K` | `3.98e-13 K` | `1e-4 K` |
| `static_reaction_balance` | `static` | `relative_reaction_balance_error` | `2.88e-13` | `1e-6` |
| `convergence_gci_synthetic` | `static` | `max_gci_function_error` | `5.11e-13` | `1e-4` |
| `thermoelastic_q4_constrained_bar` | `thermoelastic` | `relative_axial_thermal_stress_error` | `4.97e-16` | `0.1%` |
| `buckling_q4_euler_column` | `buckling` | `relative_critical_load_error` | `0.785%` | `10.0%` |
| `plasticity_t10_uniaxial_yield` | `plasticity` | `max_eq_plastic_strain` | `0.01752` | `> 0` |
| `contact_q4_rigid_stop` | `contact` | `max_penetration_m` | `2.49e-5 m` | `1e-4 m` |

![CrucibleFEA Verification and Validation Benchmarks](docs/assets/crucible_vv_benchmarks.png)

Additional measured checks:
- **Test suite:** `147` Google Tests + `crucible_c_abi_smoke` pass (`100%`).
- **Agent token budget:** `cold_workflow` = `17,712` bytes (`<= 20,000` byte gate); `capabilities_compact` = `7,570` bytes.
- **Scale & performance:** OpenMP parallel T10 assembly with deterministic thread-ordered triplet merge; `SpatialGrid` O(1) amortized k-NN lookup in [surface_exchange.hpp](src/surface_exchange.hpp); optional CHOLMOD and MUMPS direct backends.

---

## Agent Contract & Exit Codes (`sim-contract-v2`)

| Exit Code | Meaning | Behavior |
| :--- | :--- | :--- |
| `0` | `ok` | Completed with `verified`, `converged`, or `usable_with_caveats` |
| `2` | `usage_error` | Invalid CLI flags or missing arguments |
| `3` | `schema_error` | Unknown job keys, bad types, or missing required fields |
| `4` | `validation_error` | Invalid mesh, missing BC sets, or exchange projection distance exceeded |
| `5` | `resource_error` | Over memory/thread budget without `--force-budget` |
| `6` | `solver_error` | Singular system or non-convergence |
| `7` | `io_error` | Missing mesh/job file or output directory conflict |
| `8` | `verification_failed` | Fail-closed mandatory check failure (no plots, no verified claim) |

See [docs/agent-usage.md](docs/agent-usage.md), [docs/sim-contract-v2.md](docs/sim-contract-v2.md), [docs/fsi-cht-exchange-v1.md](docs/fsi-cht-exchange-v1.md), and [SKILL.md](SKILL.md) for the complete MCP and CLI reference.
