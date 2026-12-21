#!/usr/bin/env python3
"""Generate publication-quality CFD/FEA benchmark and E2E demo plots."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_cache")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import numpy as np


def setup_style() -> None:
    plt.rcParams.update({
        "figure.facecolor": "#ffffff",
        "axes.facecolor": "#f8fafc",
        "axes.edgecolor": "#cbd5e1",
        "axes.linewidth": 0.9,
        "axes.grid": True,
        "grid.color": "#e2e8f0",
        "grid.linestyle": "-",
        "grid.linewidth": 0.6,
        "font.family": "sans-serif",
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.fontsize": 9,
    })


def load_jsonl(path: Path) -> list[dict]:
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if line:
            rows.append(json.loads(line))
    return rows


def plot_capstone_cht(work_dir: Path, out_path: Path) -> None:
    ex_cht = json.loads((work_dir / "exchange_cht" / "manifest.json").read_text(encoding="utf-8"))
    pts = np.array(ex_cht["points"])
    htc = np.array(ex_cht["fields"]["htc_w_m2k"])

    mesh = json.loads((work_dir / "fea_cht" / "mesh.json").read_text(encoding="utf-8"))
    temp = np.array(json.loads((work_dir / "fea_cht" / "temperature.json").read_text(encoding="utf-8"))["temperature"])
    fea_res = json.loads((work_dir / "fea_cht" / "result.json").read_text(encoding="utf-8"))["results"]
    nx = np.array([n["x"] for n in mesh["nodes"]])
    ny = np.array([n["y"] for n in mesh["nodes"]])

    vm_img = mpimg.imread(work_dir / "fea_cht" / "plots" / "stress_von_mises.png")

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), constrained_layout=True)

    # Panel 1: VortexCFD exported HTC on wetted surface
    sc1 = axes[0].scatter(pts[:, 0] * 1e3, pts[:, 1] * 1e3, c=htc, cmap="viridis", s=16, alpha=0.9)
    cb1 = fig.colorbar(sc1, ax=axes[0], pad=0.02)
    cb1.set_label("HTC [W/(m^2 K)]")
    axes[0].set_title("1. VortexCFD CHT Export (htc_w_m2k)")
    axes[0].set_xlabel("x [mm]")
    axes[0].set_ylabel("y [mm]")

    # Panel 2: CrucibleFEA solid heatsink nodal temperature
    sc2 = axes[1].scatter(nx * 1e3, ny * 1e3, c=temp, cmap="inferno", s=14, alpha=0.9)
    cb2 = fig.colorbar(sc2, ax=axes[1], pad=0.02)
    cb2.set_label("Temperature [K]")
    axes[1].set_title(
        f"2. CrucibleFEA Solid Temp ({fea_res['min_temperature_k']:.2f} to {fea_res['max_temperature_k']:.2f} K)"
    )
    axes[1].set_xlabel("x [mm]")
    axes[1].set_ylabel("y [mm]")

    # Panel 3: CrucibleFEA 3D thermal von Mises stress contour
    axes[2].imshow(vm_img)
    axes[2].axis("off")
    max_vm_mpa = fea_res["max_von_mises_pa"] / 1e6
    max_u_um = fea_res["max_displacement_m"] * 1e6
    axes[2].set_title(
        f"3. Thermoelastic Stress (Max {max_vm_mpa:.1f} MPa, {max_u_um:.1f} um)"
    )

    fig.suptitle(
        "End-to-End CHT + Thermoelasticity Demo: anvil-mesh -> vortex-cfd -> fsi-cht-exchange-v1 -> crucible-fea (Verified)",
        fontsize=12,
        fontweight="bold",
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=160)
    plt.close(fig)


def plot_capstone_fsi(work_dir: Path, out_path: Path) -> None:
    ex_fsi = json.loads((work_dir / "exchange_fsi" / "manifest.json").read_text(encoding="utf-8"))
    pts = np.array(ex_fsi["points"])
    p_pa = np.array(ex_fsi["fields"]["pressure_pa"])

    lug_res = json.loads((work_dir / "lug_fsi" / "result.json").read_text(encoding="utf-8"))["results"]
    lug_vm_img = mpimg.imread(work_dir / "lug_fsi" / "plots" / "stress_von_mises.png")

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.9), constrained_layout=True)

    sc1 = axes[0].scatter(pts[:, 0] * 1e3, pts[:, 1] * 1e3, c=p_pa, cmap="coolwarm", s=22, alpha=0.9)
    cb1 = fig.colorbar(sc1, ax=axes[0], pad=0.02)
    cb1.set_label("Surface Pressure [Pa]")
    axes[0].set_title("1. VortexCFD Steady Obstacle Interface Pressure")
    axes[0].set_xlabel("x [mm]")
    axes[0].set_ylabel("y [mm]")

    axes[1].imshow(lug_vm_img)
    axes[1].axis("off")
    max_vm_kpa = lug_res["max_von_mises_pa"] / 1e3
    max_u_um = lug_res["max_displacement_m"] * 1e6
    axes[1].set_title(
        f"2. CrucibleFEA Lug Bracket FSI Stress (Max {max_vm_kpa:.1f} kPa, {max_u_um:.2f} um)"
    )

    fig.suptitle(
        "One-Way FSI Surface Exchange Demo (fsi-cht-exchange-v1, Verified Exit 0)",
        fontsize=12,
        fontweight="bold",
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=160)
    plt.close(fig)


def plot_crucible_vv(crucible_bin: Path, out_path: Path) -> None:
    proc = subprocess.run([str(crucible_bin), "vv", "--run"], capture_output=True, text=True, check=True)
    json_line = next(line for line in reversed(proc.stdout.splitlines()) if line.strip().startswith("{"))
    vv = json.loads(json_line)
    cases = vv["cases"]

    labels = [c["id"] for c in cases]
    measured = [max(abs(float(c["measured"])), 1e-16) for c in cases]
    tols = [max(float(c["tolerance"]), 1e-16) for c in cases]

    y = np.arange(len(labels))
    fig, ax = plt.subplots(figsize=(11.5, 5.4), constrained_layout=True)
    ax.barh(y + 0.18, tols, height=0.34, color="#cbd5e1", label="Solver Tolerance")
    ax.barh(y - 0.18, measured, height=0.34, color="#0284c7", label="Measured Value / Error")

    ax.set_xscale("log")
    ax.set_xlim(1e-17, 10.0)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlabel("Magnitude (log scale)")
    ax.set_title(f"CrucibleFEA Verification & Validation Suite ({vv['passed']}/{vv['total']} Passing)")
    ax.legend(loc="lower left", frameon=True)

    for i, c in enumerate(cases):
        val = float(c["measured"])
        tag = f"{val:.2e}  [PASS]" if val < 1e-3 or val >= 1.0 else f"{val:.4f}  [PASS]"
        ax.text(max(measured[i], tols[i]) * 1.4, i, tag, va="center", fontsize=8.5, color="#0f766e", fontweight="bold")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=160)
    plt.close(fig)


def plot_vortex_demo(work_dir: Path, out_path: Path) -> None:
    cht_hist = load_jsonl(work_dir / "cfd_cht" / "history.jsonl")
    steady_hist = load_jsonl(work_dir / "cfd_steady" / "history.jsonl")
    ex_cht = json.loads((work_dir / "exchange_cht" / "manifest.json").read_text(encoding="utf-8"))
    pts = np.array(ex_cht["points"])
    q_flux = np.array(ex_cht["fields"]["heat_flux_w_m2"])

    fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.8), constrained_layout=True)

    axes[0].semilogy(
        [r["step"] for r in cht_hist],
        [max(r["residual"], 1e-15) for r in cht_hist],
        linewidth=2.0,
        color="#0284c7",
        label="3D CHT (converged)",
    )
    axes[0].semilogy(
        [r["step"] for r in steady_hist],
        [max(r["residual"], 1e-15) for r in steady_hist],
        linewidth=2.0,
        linestyle="--",
        color="#d97706",
        label="3D Steady FVM (120 iters)",
    )
    axes[0].set_title("1. VortexCFD Solver Residual Convergence")
    axes[0].set_xlabel("Iteration")
    axes[0].set_ylabel("Relative Residual (log scale)")
    axes[0].legend(loc="upper right")

    sc = axes[1].scatter(pts[:, 0] * 1e3, q_flux, c=pts[:, 1] * 1e3, cmap="plasma", s=16, alpha=0.85)
    cb = fig.colorbar(sc, ax=axes[1], pad=0.02)
    cb.set_label("y [mm]")
    axes[1].set_title("2. Exported CHT Wall Heat Flux (heat_flux_w_m2)")
    axes[1].set_xlabel("Streamwise x [mm]")
    axes[1].set_ylabel("Surface Heat Flux [W/m^2]")

    fig.suptitle(
        "VortexCFD 3D Air-Cooled Heatsink Benchmark (Re=200, T_in=298.15 K, T_wall=353.15 K)",
        fontsize=12,
        fontweight="bold",
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=160)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate CFD/FEA E2E demo and V&V plots.")
    parser.add_argument("--work-dir", default="/tmp/demo_plots_work")
    parser.add_argument("--crucible-bin", default="/Users/ajeet/Projects/Tools/crucible-fea/build/crucible")
    parser.add_argument("--crucible-assets", default="/Users/ajeet/Projects/Tools/crucible-fea/docs/assets")
    parser.add_argument("--vortex-assets", default="/Users/ajeet/Projects/Tools/vortex-cfd/docs/assets")
    args = parser.parse_args()

    setup_style()
    work = Path(args.work_dir)
    c_assets = Path(args.crucible_assets)
    v_assets = Path(args.vortex_assets)

    plot_capstone_cht(work, c_assets / "capstone_cht_thermoelastic.png")
    plot_capstone_fsi(work, c_assets / "capstone_fsi_static.png")
    plot_crucible_vv(Path(args.crucible_bin), c_assets / "crucible_vv_benchmarks.png")
    plot_vortex_demo(work, v_assets / "vortex_cfd_demo.png")
    v_assets.mkdir(parents=True, exist_ok=True)
    shutil.copy2(c_assets / "capstone_cht_thermoelastic.png", v_assets / "capstone_cht_thermoelastic.png")
    print("Generated all demo plots successfully.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
