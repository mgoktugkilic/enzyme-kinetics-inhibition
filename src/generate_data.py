"""
Step 1 - Data simulation.

Creates data/enzyme_kinetics_data.csv with noisy initial velocities for the
baseline and the three inhibited conditions.

Run:  python src/generate_data.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

import config as cfg
from enzyme_kinetics import simulate_condition, inhibited_velocity

ROOT = Path(__file__).resolve().parents[1]


def make_dataset(rng):
    rows = []
    for cond in cfg.CONDITIONS:
        S_all, v_obs = simulate_condition(cfg.S_VALUES, cfg.VMAX_TRUE, cfg.KM_TRUE,
                                          cfg.I_CONC, cfg.KI, cond, cfg.N_REP,
                                          cfg.NOISE_ABS, cfg.NOISE_REL, rng)
        rep = np.repeat(np.arange(1, cfg.N_REP + 1), len(cfg.S_VALUES))
        v_true = inhibited_velocity(S_all, cfg.VMAX_TRUE, cfg.KM_TRUE, cfg.I_CONC, cfg.KI, cond)
        rows.append(pd.DataFrame({"condition": cond,
                                  "inhibitor_uM": 0.0 if cond == "none" else cfg.I_CONC,
                                  "replicate": rep,
                                  "S_uM": S_all,
                                  "v_uM_per_min": v_obs,
                                  "v_true_uM_per_min": v_true}))
    return pd.concat(rows, ignore_index=True)


if __name__ == "__main__":
    rng = np.random.default_rng(cfg.SEED)
    df = make_dataset(rng)
    out = ROOT / "data" / "enzyme_kinetics_data.csv"
    df.round(4).to_csv(out, index=False)
    print(f"Saved {len(df)} rows -> {out.relative_to(ROOT)}")
    print(df.groupby("condition")["v_uM_per_min"].describe().round(2))
