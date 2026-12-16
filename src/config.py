"""Simulation settings shared by all scripts (change here, everything follows)."""
import numpy as np

# "True" kinetic constants of the simulated enzyme
VMAX_TRUE = 100.0      # µM/min
KM_TRUE = 5.0          # µM

# Inhibitor
I_CONC = 10.0          # µM  inhibitor concentration
KI = 10.0              # µM  inhibition constant  -> alpha = 1 + I/Ki = 2

# Experimental design
S_VALUES = np.linspace(0.5, 50.0, 12)   # µM, 12 substrate concentrations
N_REP = 3                               # replicates per [S]

# Noise model: sigma(v) = NOISE_ABS + NOISE_REL * v_true
NOISE_ABS = 0.5        # µM/min  (constant instrument error)
NOISE_REL = 0.05       # 5 % proportional error

# Order of conditions in every table / figure
CONDITIONS = ["none", "competitive", "non-competitive", "uncompetitive"]
LABELS = {"none": "No inhibitor (baseline)",
          "competitive": "Competitive",
          "non-competitive": "Non-competitive",
          "uncompetitive": "Uncompetitive"}

SEED = 42              # random seed for reproducibility
N_MONTE_CARLO = 1000   # repeated simulated experiments for the robustness test
