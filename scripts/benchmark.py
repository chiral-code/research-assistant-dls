"""Benchmark: how well does the rod fit recover length from simulated data?

Run:  python scripts/benchmark.py  [--reps 20] [--out docs]

Three checks, all on simulated correlograms (173 deg, 633 nm, water, 25 C):
  1. Noise: recovery of median length across noise levels and true lengths.
  2. Diameter error: fit with the diameter off by 0.5x and 2x.
  3. Naive approach: what you get by inverting the instrument Z-average.

Important: the simulator and the fitter share the same physics, so this
tests noise robustness and diameter sensitivity, not whether the rigid-rod
model is right for real fibrils. That needs AFM ground truth.
"""

import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from dlsfibril import cumulants_fit, default_tau, fit_rod, length_from_dh, simulate_g2  # noqa: E402

D_TRUE = 10e-9
SIGMA = 0.3
LENGTHS = [0.2e-6, 1e-6, 3e-6]
NOISES = [5e-4, 2e-3, 1e-2]
D_FACTORS = [0.5, 1.0, 2.0]


def run(reps):
    tau = default_tau()
    rows = []
    for L in LENGTHS:
        for noise in NOISES:
            for fac in D_FACTORS:
                fit_L, naive_L = [], []
                for seed in range(reps):
                    g2 = simulate_g2(tau, L, D_TRUE, SIGMA, 0.9, noise, seed=seed)
                    r = fit_rod(tau, g2, D_TRUE * fac)
                    fit_L.append(r.L_median_m / L)
                    cum = cumulants_fit(tau, g2)
                    naive_L.append(length_from_dh(cum.z_average_m, D_TRUE * fac) / L)
                fit_L, naive_L = np.array(fit_L), np.array(naive_L)
                rows.append(dict(
                    L_true_um=L * 1e6, noise=noise, d_factor=fac,
                    fit_bias_pct=100 * (np.median(fit_L) - 1),
                    fit_spread_pct=100 * np.std(fit_L),
                    naive_bias_pct=100 * (np.median(naive_L) - 1),
                ))
    return rows


def write(rows, out):
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "benchmark.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    lines = ["| True L (µm) | Noise | d used | Fit bias | Fit spread | Z-avg inversion bias |",
             "|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['L_true_um']:.1f} | {r['noise']:g} | {r['d_factor']:g}× "
                     f"| {r['fit_bias_pct']:+.1f}% | {r['fit_spread_pct']:.1f}% "
                     f"| {r['naive_bias_pct']:+.1f}% |")
    md = "\n".join(lines)
    with open(os.path.join(out, "benchmark.md"), "w") as f:
        f.write(md + "\n")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
        for L in LENGTHS:
            sub = [r for r in rows if r["L_true_um"] == L * 1e6 and r["d_factor"] == 1.0]
            axes[0].errorbar([r["noise"] for r in sub], [r["fit_bias_pct"] for r in sub],
                             yerr=[r["fit_spread_pct"] for r in sub], marker="o",
                             capsize=3, label=f"L = {L * 1e6:g} µm")
            sub = [r for r in rows if r["L_true_um"] == L * 1e6 and r["noise"] == 2e-3]
            axes[1].plot([r["d_factor"] for r in sub], [r["fit_bias_pct"] for r in sub],
                         marker="o", label=f"L = {L * 1e6:g} µm")
        axes[0].set_xscale("log")
        axes[0].set_xlabel("noise on g₂")
        axes[0].set_ylabel("length error (%)")
        axes[0].set_title("Noise (correct diameter)")
        axes[1].set_xscale("log", base=2)
        axes[1].set_xlabel("diameter used / true diameter")
        axes[1].set_title("Diameter error (noise 0.002)")
        for ax in axes:
            ax.axhline(0, c="gray", lw=0.8)
            ax.grid(alpha=0.3)
            ax.legend()
        fig.tight_layout()
        fig.savefig(os.path.join(out, "benchmark.png"), dpi=150)
    except ImportError:
        pass
    return md


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--out", default="docs")
    a = ap.parse_args()
    print(write(run(a.reps), a.out))
