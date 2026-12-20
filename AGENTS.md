# Project Context, CrucibleFEA Product Repository

## Goal
Maintain the open-source C++20 solver product: kernel library, `crucible` CLI,
versioned JSON job and result contract, verification, explanation, built-in
plots and reports, batch runner and generated MCP wrapper. Keep the product
lean, forkable and focused. Case studies, CAD, website and portfolio live in
the companion `FEA-studies` repository and consume a tagged product release.

## Scope boundaries
- In this repo: solver kernel headers in `src/`, CLI and MCP, schemas, tests,
  small examples and example mesh, technical docs, product CI, install/export.
- Not in this repo: case-study drivers, large CAD, generated study output,
  website source or built site, personal notes, benchmark drivers for specific
  hardware studies.

## Style Rules
- No em dashes, no double hyphens, no triple hyphens in prose, comments or docs.
  Use punctuation or restructure sentences. CLI flags are the exception where
  they are literal command syntax.
- C++: 4-space indentation, K&R braces, no tabs, no trailing whitespace,
  snake_case locals, PascalCase types, SCREAMING_SNAKE_CASE constants,
  `enum class`, header-only core logic with `#pragma once` and `inline`.
- JavaScript: ES6+ modules, 2-space indentation, single quotes, semicolons.
- Python: stdlib where possible, numpy and matplotlib only for study scripts,
  argparse command line interface.

## Commands
- Configure and build: `cmake -B build && cmake --build build --parallel`
- Tests: `ctest --test-dir build --output-on-failure`
- CLI registry: `./build/crucible capabilities`
- Example verified run: `./build/crucible run examples/jobs/lug_static.json`
- Report: `./build/crucible report examples/jobs/runs/lug_static`
- Resource check: `python3 scripts/measure_resources.py --quick`
- Baseline check: `python3 scripts/measure_resources.py --baseline scripts/resource-baseline.json`
- Install smoke: `cmake --install build --prefix build/install`
- MCP: `./build/crucible mcp` (stdio JSON-RPC, tools generated from registry)

## Architecture invariants
- `src/registry.hpp` is the single source of truth for commands, analyses,
  maturity, checks, plots, explanation sections, verdicts, exit and error codes
  and MCP tool schemas. `registry::validate_registry()` runs in `capabilities`
  and `mcp`; tests reject incomplete declarations.
- Mandatory verification checks and thresholds are solver-owned. Jobs may only
  tighten them; loosening is rejected. A failed mandatory check returns exit 8,
  error code `verification_failed`, status error, verdict failed, no plots and
  no field outputs, and never a verified claim.
- All inputs are SI in schema v1. Unsupported or skipped mesh elements are
  recorded and fail validation for stable analyses; no silent skipping.
- Output directories are staged in a hidden sibling and published atomically;
  existing outputs are not overwritten without explicit overwrite.
- Solver logs stay out of stdout (`logs/solver.log`); stdout is compact JSON.
- Deterministic engineering values and `fields_hash` for the same job, mesh,
  build and platform; timings excluded. Report and explanation text are
  deterministic from run facts.
- Install/export: `crucible_fea` exposes build and install include directories;
  Eigen is a private implementation detail of `src/crucible_fea.cpp`; OpenMP is
  a public dependency in the package config.

## Tests and verification checklist
- 137 Google Tests in `tests/fea_test.cpp` cover kernel elements, solvers,
  preconditioners, thermal, modal, verification and fail-closed negative cases,
  registry completeness, schema/docs drift, loader honesty, explanation coverage,
  report rendering from result alone, drift, deterministic CLI rerun, plots, MCP,
  scaffold, C ABI, shift-invert modal and optional external backend hooks.
- Product CI runs build, CTest, example verified run smoke check and
  install/export smoke check on Ubuntu and macOS.
- When changing solver behavior, keep the example jobs verified and rerun the
  resource baseline check.

## Docs
- `README.md`: user-facing product overview and quick start.
- `docs/agent-usage.md`: full agent contract, job fields, boundary conditions,
  verification, plots, report, drift, MCP, exit codes and limits.
- `SKILL.md`: concise agent skill for pointing coding agents at the product.
- `CHANGELOG.md`: product version history.
- `CONTRIBUTING.md`: development and contribution rules.
