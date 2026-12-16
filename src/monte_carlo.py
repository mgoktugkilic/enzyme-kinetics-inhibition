"""
Robustness test (Monte Carlo).

One simulated experiment can be lucky or unlucky. Here the whole experiment is
repeated N_MONTE_CARLO times with new random noise; each time both methods are
fitted and the inhibition type is classified. We report
  * relative error of the estimated parameters:  100 * (estimate - true) / true
  * classification accuracy of each method         (correct / N)

Outputs
    results/monte_carlo_summary.csv
    results/figures/fig3_monte_carlo.png
"""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import config as cfg
from enzyme_kinetics import (simulate_condition, fit_michaelis_menten,
                             fit_lineweaver_burk, classify_inhibition)

ROOT = Path(__file__).resolve().parents[1]


def true_params(cond):
    a = 1 + cfg.I_CONC / cfg.KI
    return {"none": (cfg.VMAX_TRUE, cfg.KM_TRUE),
            "competitive": (cfg.VMAX_TRUE, cfg.KM_TRUE * a),
            "non-competitive": (cfg.VMAX_TRUE / a, cfg.KM_TRUE),
            "uncompetitive": (cfg.VMAX_TRUE / a, cfg.KM_TRUE / a)}[cond]


def run(n_sim, rng):
    records = []
    for sim in range(n_sim):
        fits = {}
        for cond in cfg.CONDITIONS:
            S, v = simulate_condition(cfg.S_VALUES, cfg.VMAX_TRUE, cfg.KM_TRUE, cfg.I_CONC,
                                      cfg.KI, cond, cfg.N_REP, cfg.NOISE_ABS, cfg.NOISE_REL, rng)
            fits[cond] = {"NLS": fit_michaelis_menten(S, v), "LB": fit_lineweaver_burk(S, v)}
        for cond in cfg.CONDITIONS:
            Vt, Kt = true_params(cond)
            for m in ("NLS", "LB"):
                f = fits[cond][m]
                pred = "none" if cond == "none" else classify_inhibition(fits["none"][m], f)[0]
                records.append({"sim": sim, "condition": cond, "method": m,
                                "Vmax_err_pct": 100 * (f["Vmax"] - Vt) / Vt,
                                "Km_err_pct": 100 * (f["Km"] - Kt) / Kt,
                                "correct": pred == cond, "predicted": pred})
    return pd.DataFrame(records)


def plot(res, out):
    conds = cfg.CONDITIONS
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8), constrained_layout=True)
    pos = np.arange(len(conds))
    for ax, col, title in ((axes[0], "Vmax_err_pct", "A  Error in Vmax"),
                           (axes[1], "Km_err_pct", "B  Error in Km")):
        for k, (m, fc, lab) in enumerate((("NLS", "#444444", "Non-linear fit"),
                                          ("LB", "#b5b5b5", "Lineweaver-Burk"))):
            data = [res.query("condition == @c and method == @m")[col] for c in conds]
            bp = ax.boxplot(data, positions=pos + (k - 0.5) * 0.38, widths=0.32,
                            patch_artist=True, showfliers=False,
                            medianprops={"color": "white" if m == "NLS" else "#191919", "lw": 1.5})
            for b in bp["boxes"]:
                b.set(facecolor=fc, edgecolor=fc)
                if m == "LB":
                    b.set_hatch("//")
            ax.plot([], [], marker="s", ls="", color=fc, label=lab)
        ax.axhline(0, color="#888888", lw=0.8)
        ax.set_xticks(pos, ["Baseline", "Competitive", "Non-comp.", "Uncomp."], fontsize=9)
        ax.set(ylabel="Relative error (%)", title=title)
        ax.grid(axis="x", visible=False)
        ax.legend(fontsize=8, frameon=False)

    acc = (res[res.condition != "none"].groupby(["condition", "method"])["correct"]
           .mean().mul(100).unstack().reindex(conds[1:]))
    x = np.arange(len(acc))
    b1 = axes[2].bar(x - 0.2, acc["NLS"], 0.38, color="#444444", label="Non-linear fit")
    b2 = axes[2].bar(x + 0.2, acc["LB"], 0.38, color="#b5b5b5", hatch="//",
                     edgecolor="white", label="Lineweaver-Burk")
    axes[2].bar_label(b1, fmt="%.1f", fontsize=8)
    axes[2].bar_label(b2, fmt="%.1f", fontsize=8)
    axes[2].set_xticks(x, ["Competitive", "Non-competitive", "Uncompetitive"], fontsize=9)
    axes[2].set(ylabel="Correctly classified (%)", ylim=(0, 122),
                title="C  Classification accuracy")
    axes[2].grid(axis="x", visible=False)
    axes[2].legend(fontsize=8, frameon=False, loc="upper center", ncol=2)
    fig.suptitle(f"Monte Carlo robustness test: {res.sim.nunique()} simulated experiments",
                 fontsize=12)
    fig.savefig(out, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    rng = np.random.default_rng(cfg.SEED + 1)
    res = run(cfg.N_MONTE_CARLO, rng)

    def iqr(s):
        return np.percentile(s, 75) - np.percentile(s, 25)

    summary = (res.groupby(["condition", "method"], sort=False)
               .agg(Vmax_bias_pct=("Vmax_err_pct", "median"),
                    Vmax_IQR_pct=("Vmax_err_pct", iqr),
                    Km_bias_pct=("Km_err_pct", "median"),
                    Km_IQR_pct=("Km_err_pct", iqr),
                    accuracy_pct=("correct", lambda s: 100 * s.mean()))
               .reset_index())
    summary.round(2).to_csv(ROOT / "results" / "monte_carlo_summary.csv", index=False)
    plot(res, ROOT / "results" / "figures" / "fig3_monte_carlo.png")
    print(summary.round(2).to_string(index=False))
    print("\nMost frequent wrong labels:")
    wrong = res[(~res.correct) & (res.condition != "none")]
    print(wrong.groupby(["method", "condition", "predicted"]).size().to_string())
