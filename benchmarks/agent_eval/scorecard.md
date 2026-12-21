# Agent Evaluation Scorecard (`sim-contract-v2`)

Measured scripted end-to-end agent evaluation results across `crucible-fea` and `vortex-cfd` (with `anvil-mesh` 641 KB release binary on `PATH`).

## 1. CrucibleFEA (`scripts/agent_eval.py --mode scripted`)

- **Pass rate:** `6 / 6` (`0` skipped, `0` failed)
- **Total CLI calls:** `16`
- **Total stdout:** `29,688` bytes (~`7,422` tokens)
- **Cold workflow token budget (`measure_agent_tokens.py`):** `17,829` bytes (`<= 20,000` byte gate)

| Task | Calls | Stdout Bytes | Elapsed (ms) | Verdict |
| :--- | ---: | ---: | ---: | :--- |
| `T1_bracket_step_to_verified` (STEP -> `anvil` -> `crucible`) | 4 | 6,280 | 323.8 | `verified` |
| `T2_lug_static_approval_and_reuse` | 4 | 7,801 | 285.7 | `verified` |
| `T3_thermoelastic_bar` | 2 | 4,050 | 41.8 | `verified` |
| `T4_euler_buckling` | 2 | 3,871 | 39.0 | `verified` |
| `T5_t10_plasticity` | 2 | 3,758 | 3,441.2 | `verified` |
| `T6_q4_contact` | 2 | 3,928 | 42.7 | `verified` |

## 2. VortexCFD (`scripts/agent_eval.py`)

- **Pass rate:** `4 / 4` (`0` failures)
- **Total CLI calls:** `8`
- **Total stdout:** `11,271` bytes (~`2,816` tokens)

| Task | Calls | Stdout Bytes | Approx Tokens | Elapsed (ms) |
| :--- | ---: | ---: | ---: | ---: |
| `RT-A run example` | 2 | 3,350 | 837 | 1,293 |
| `RT-B authoring check` | 1 | 436 | 109 | 4 |
| `RT-C sweep` | 2 | 1,355 | 338 | 220 |
| `RT-D diagnose run` | 3 | 6,130 | 1,532 | 36 |

## 3. CLI Friction Fixes Landed

1. **`crucible vv --run` pure JSON stdout:** Silenced `cfg.verbose` in `run_static_t10_cantilever_bending()` and `run_static_nafems_le1_elliptic_membrane()` so `crucible vv --run` emits valid JSON with zero solver log lines on stdout.
2. **`crucible check <job.json>` parity:** `crucible check` now accepts a job JSON directly (delegating to `validate_command`) in addition to `<run_dir>` / `result.json`, matching `vortex check <job.json>`.
3. **`vortex export-surface` non-TTY JSON default:** Uses `contract::json_output(json)` so piped/agent invocations emit compact JSON automatically without requiring `--json`.
