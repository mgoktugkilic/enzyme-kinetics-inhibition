"""
Steps 2-6 - Fitting, linearization, error analysis, classification, visualization.

Reads a kinetics CSV (default: data/enzyme_kinetics_data.csv) with columns
    condition, S_uM, v_uM_per_min
The condition called "none" is used as the baseline. Any experimental dataset
in this format can be analysed:  python src/run_analysis.py path/to/your.csv

Outputs
    results/summary_table.csv            - parameters, SEs, R^2, RMSE, inhibition type
    results/figures/fig1_dashboard.png   - 3-panel figure (MM fit, Lineweaver-Burk, RMSE)
    results/figures/fig2_residuals.png   - residuals of both methods for every condition
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import config as cfg
from enzyme_kinetics import (fit_michaelis_menten, fit_lineweaver_burk,
                             rmse, r_squared, classify_inhibition, michaelis_menten)

ROOT = Path(__file__).resolve().parents[1]
FIG_DIR = ROOT / "results" / "figures"

COLORS = {"none": "#257de0", "competitive": "#f47230",
          "non-competitive": "#00b894", "uncompetitive": "#6a4ce2"}
MARKERS = {"none": "o", "competitive": "s", "non-competitive": "^", "uncompetitive": "D"}
TEXT, GRID = "#191919", "#e5e5e5"

plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#888888", "axes.labelcolor": TEXT,
                     "xtick.color": "#555555", "ytick.color": "#555555",
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8})


def analyse(df):
    """Fit both models to every condition and classify the inhibition type."""
    fits = {}
    for cond, g in df.groupby("condition", sort=False):
        S, v = g["S_uM"].to_numpy(), g["v_uM_per_min"].to_numpy()
        nls = fit_michaelis_menten(S, v)
        lb = fit_lineweaver_burk(S, v)
        for f in (nls, lb):
            f["RMSE"] = rmse(v, f["v_pred"])
            f["R2"] = r_squared(v, f["v_pred"])
            f["residuals"] = v - f["v_pred"]
        fits[cond] = {"S": S, "v": v, "NLS": nls, "LB": lb}

    rows = []
    for cond, d in fits.items():
        for method, name in (("NLS", "Non-linear MM (curve_fit)"),
                             ("LB", "Lineweaver-Burk (linregress)")):
            f = d[method]
            if cond == "none":
                inh_type, dV, dK = "baseline", "-", "-"
            else:
                inh_type, dV, dK = classify_inhibition(fits["none"][method], f)
            rows.append({"condition": cond, "method": name,
                         "Vmax_app": f["Vmax"], "Vmax_SE": f["Vmax_SE"],
                         "Km_app": f["Km"], "Km_SE": f["Km_SE"],
                         "Vmax_change": dV, "Km_change": dK,
                         "R2_v_space": f["R2"], "RMSE_v_space": f["RMSE"],
                         "R2_reciprocal_space": f.get("R2_reciprocal", np.nan),
                         "predicted_inhibition": inh_type,
                         "true_inhibition": cond if cond in cfg.CONDITIONS else "unknown"})
    return fits, pd.DataFrame(rows)


def plot_dashboard(fits, out):
    fig, axes = plt.subplots(1, 3, figsize=(16, 5.0), constrained_layout=True)
    ax1, ax2, ax3 = axes
    S_smooth = np.linspace(0, cfg.S_VALUES.max() * 1.05, 300)

    # (A) Michaelis-Menten plot
    for cond, d in fits.items():
        c = COLORS.get(cond, "#666666")
        ax1.scatter(d["S"], d["v"], s=28, marker=MARKERS.get(cond, "o"), color=c,
                    edgecolor="white", linewidth=0.8, zorder=3, label=cfg.LABELS.get(cond, cond))
        ax1.plot(S_smooth, michaelis_menten(S_smooth, d["NLS"]["Vmax"], d["NLS"]["Km"]),
                 color=c, lw=2)
        ax1.plot(S_smooth, michaelis_menten(S_smooth, d["LB"]["Vmax"], d["LB"]["Km"]),
                 color=c, lw=1.5, ls="--", alpha=0.8)
    ax1.plot([], [], color="#444444", lw=2, label="Non-linear fit")
    ax1.plot([], [], color="#444444", lw=1.5, ls="--", label="Lineweaver-Burk fit")
    ax1.set(xlabel="[S] (µM)", ylabel="v (µM/min)", title="A  Michaelis-Menten fits")
    ax1.set_ylim(bottom=0)
    ax1.legend(fontsize=8, frameon=False, loc="lower right")

    # (B) Lineweaver-Burk plot (lines extended to the negative x axis)
    x_line = np.linspace(-0.45, 1.0 / cfg.S_VALUES.min() * 1.05, 200)
    for cond, d in fits.items():
        c = COLORS.get(cond, "#666666")
        lb = d["LB"]
        ax2.scatter(1 / d["S"], 1 / d["v"], s=28, marker=MARKERS.get(cond, "o"), color=c,
                    edgecolor="white", linewidth=0.8, zorder=3, label=cfg.LABELS.get(cond, cond))
        ax2.plot(x_line, lb["slope"] * x_line + lb["intercept"], color=c, lw=1.5)
    ax2.axhline(0, color="#888888", lw=0.8)
    ax2.axvline(0, color="#888888", lw=0.8)
    ax2.set(xlabel="1/[S] (1/µM)", ylabel="1/v (min/µM)", title="B  Lineweaver-Burk plot")
    ax2.legend(fontsize=8, frameon=False, loc="upper left")

    # (C) RMSE comparison in velocity space
    conds = list(fits)
    x = np.arange(len(conds))
    r_nls = [fits[c]["NLS"]["RMSE"] for c in conds]
    r_lb = [fits[c]["LB"]["RMSE"] for c in conds]
    b1 = ax3.bar(x - 0.2, r_nls, 0.38, color="#444444", label="Non-linear fit")
    b2 = ax3.bar(x + 0.2, r_lb, 0.38, color="#b5b5b5", hatch="//", edgecolor="white",
                 label="Lineweaver-Burk")
    ax3.bar_label(b1, fmt="%.2f", fontsize=8, color=TEXT)
    ax3.bar_label(b2, fmt="%.2f", fontsize=8, color=TEXT)
    ax3.set_xticks(x, [cfg.LABELS.get(c, c).replace(" (baseline)", "\n(baseline)") for c in conds],
                   fontsize=8)
    ax3.set(ylabel="RMSE of v (µM/min)", title="C  Fit error (velocity space)")
    ax3.grid(axis="x", visible=False)
    ax3.legend(fontsize=8, frameon=False)

    fig.suptitle("Enzyme kinetics: non-linear Michaelis-Menten vs Lineweaver-Burk "
                 "(simulated data)", fontsize=12, color=TEXT)
    fig.savefig(out, dpi=200)
    plt.close(fig)


def plot_residuals(fits, out):
    conds = list(fits)
    fig, axes = plt.subplots(1, len(conds), figsize=(4 * len(conds), 3.8),
                             sharey=True, constrained_layout=True)
    for ax, cond in zip(np.atleast_1d(axes), conds):
        d = fits[cond]
        ax.axhline(0, color="#888888", lw=0.8)
        ax.scatter(d["S"] - 0.4, d["NLS"]["residuals"], s=22, color="#444444",
                   label="Non-linear fit")
        ax.scatter(d["S"] + 0.4, d["LB"]["residuals"], s=22, facecolor="white",
                   edgecolor="#444444", marker="s", label="Lineweaver-Burk")
        ax.set(title=cfg.LABELS.get(cond, cond), xlabel="[S] (µM)")
    np.atleast_1d(axes)[0].set_ylabel("Residual  v_obs − v_pred (µM/min)")
    np.atleast_1d(axes)[0].legend(fontsize=8, frameon=False)
    fig.suptitle("Residuals of both methods in velocity space (simulated data)",
                 fontsize=12, color=TEXT)
    fig.savefig(out, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    data_path = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "data" / "enzyme_kinetics_data.csv"
    df = pd.read_csv(data_path)
    fits, summary = analyse(df)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    summary.round(4).to_csv(ROOT / "results" / "summary_table.csv", index=False)
    plot_dashboard(fits, FIG_DIR / "fig1_dashboard.png")
    plot_residuals(fits, FIG_DIR / "fig2_residuals.png")

    pd.set_option("display.width", 200)
    cols = ["condition", "method", "Vmax_app", "Vmax_SE", "Km_app", "Km_SE",
            "R2_v_space", "RMSE_v_space", "R2_reciprocal_space", "predicted_inhibition"]
    print(summary[cols].round(3).to_string(index=False))
