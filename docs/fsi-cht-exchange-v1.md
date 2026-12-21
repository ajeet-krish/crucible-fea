# Neutral FSI/CHT Surface Exchange Contract (`fsi-cht-exchange-v1`)

Status: active specification for `vortex-cfd` (surface exporter) and `crucible-fea` (surface BC importer).

Goal: enable clean, deterministic, solver-agnostic one-way Fluid-Structure Interaction (FSI) and Conjugate Heat Transfer (CHT) surface data exchange without linking solver internals.

## 1. Bundle Layout

An exchange bundle is either:
- A directory containing `manifest.json`, or
- A direct path to the `manifest.json` (or `.json`) file.

All coordinates and physical quantities MUST use SI units (`m`, `Pa`, `K`, `W/m2`, `W/m2K`).

## 2. Top-Level JSON Fields

| Field | Type | Required | Description |
| :--- | :--- | :--- | :--- |
| `schema_version` | integer | yes | Must be `1`. |
| `contract` | string | yes | Must be `"fsi-cht-exchange-v1"`. |
| `units` | string | yes | Must be `"SI"`. |
| `source_solver` | string | yes | Producing solver name (for example `"vortex-cfd"`). |
| `source_run_id` | string | yes | Unique run identifier or hash from the producing solver. |
| `surface_name` | string | yes | Named boundary/patch exported from the fluid mesh. |
| `dimension` | integer | yes | Spatial dimension (`2` or `3`). |
| `points` | array of `[x, y, z]` | yes | Non-empty list of source surface point coordinates in meters (2D points `[x, y]` are promoted with `z = 0`). |
| `fields` | object | yes | Map of physical field arrays, each matching `points.length`. |
| `faces` | array of `[i0, ...]` | no | Optional 0-based surface connectivity indices into `points`. |
| `fields_hash` | string | no | Optional 64-character lowercase SHA-256 hex digest of canonical source fields. |
| `metadata` | object | no | Optional diagnostic summary (`analysis`, `surface_area_m2`, `total_force_n`, `total_heat_rate_w`). |

## 3. Supported Surface Fields (`fields`)

Every present array inside `fields` MUST have length equal to `points.length` and contain only finite JSON numbers. Unavailable fields should be omitted rather than set to `null` or `NaN`.

| Key | Value Shape | Units | Sign Convention & Meaning |
| :--- | :--- | :--- | :--- |
| `pressure_pa` | `[number, ...]` | `Pa` | Fluid static gauge pressure. Positive values act inward on the solid surface (`-unit_normal`). |
| `traction_pa` | `[[tx, ty, tz], ...]` | `Pa` | Surface traction vector in global Cartesian `(x, y, z)` coordinates acting on the solid. |
| `temperature_k` | `[number, ...]` | `K` | Fluid/wall interface temperature in Kelvin. |
| `heat_flux_w_m2` | `[number, ...]` | `W/m2` | Normal wall heat flux. Positive values denote heat entering the solid domain. |
| `htc_w_m2k` | `[number, ...]` | `W/(m2*K)` | Local convective heat transfer coefficient `h >= 0`, paired with `t_ref_k`. |
| `t_ref_k` | `[number, ...]` | `K` | Local fluid reference / recovery / bulk temperature `T_ref` for convective flux `q = h * (T_ref - T)`. |
| `displacement_m` | `[[ux, uy, uz], ...]` | `m` | Solid nodal displacement vector in global Cartesian `(x, y, z)` coordinates (solid-to-fluid two-way export). |

For two-way partitioned CHT/FSI, `crucible export-surface <run_dir> [--set <name>] --out <bundle_dir>` exports `temperature_k` and/or `displacement_m`, which `vortex-cfd` ingests via `thermal.wall_exchange_file` in `case.json`.

## 4. Spatial Mapping & Fail-Closed Validation

When `crucible-fea` imports an `exchange_file` on a boundary condition:
1. It validates `schema_version`, `contract`, `units == "SI"`, finite numbers, and matching array lengths.
2. It verifies the required field(s) exist for the target BC type:
   - `pressure`: `pressure_pa`
   - `traction`: `traction_pa`
   - `temperature`: `temperature_k`
   - `heat_flux` / `surface_flux`: `heat_flux_w_m2`
   - `convection`: both `htc_w_m2k` and `t_ref_k`
3. It maps source point values onto target solid quadrature points, face centroids, or nodes via inverse-distance weighted (IDW) k-nearest neighbors (`k = 4`, power `p = 2`, exact snap within `1e-12 m`).
4. It checks the maximum nearest-neighbor distance against `exchange_max_distance_m` (default `0.05` m) and fails closed with exit code `4` (`validation_error`) if exceeded.
5. `crucible plan` hashes the resolved exchange manifest bytes into `plan_hash`, so any upstream CFD update invalidates stale approvals.
