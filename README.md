# Automated Enzyme Kinetics Modeling and Inhibition Analysis

**INF112 / MBG624 – Python – F26 · Group 8**
Beyza Karakuş · Eylül Berfin Koç · Mustafa Göktuğ Kılıç · Havvanur Kenan · Gülsen Esila Kaya

## Project summary

The kinetic parameters of an enzyme, **Vmax** and **Km**, tell us how fast it works and how strongly it binds its substrate. When an inhibitor is present, the way these two parameters change shows the inhibition mechanism. A common way to estimate them is the **Lineweaver–Burk** double-reciprocal plot, but taking 1/v makes measurement errors much larger at low substrate concentrations.

This project builds an automated Python pipeline that:

1. simulates noisy initial-velocity data for a baseline and three inhibited conditions,
2. fits the **non-linear Michaelis–Menten** model (`scipy.optimize.curve_fit`),
3. fits the **Lineweaver–Burk** linearization (`scipy.stats.linregress`),
4. compares both methods with residuals, **RMSE** and **R²**,
5. **classifies the inhibition type** automatically (competitive / non-competitive / uncompetitive / mixed),
6. summarizes everything in a pandas table and Matplotlib figures,
7. repeats the whole experiment 1000 times (Monte Carlo) to test how robust each method is.

## Repository structure

```
enzyme-kinetics-inhibition/
├── data/
│   ├── enzyme_kinetics_data.csv   # simulated dataset used in the report
│   └── README.md                  # how the data were produced
├── src/
│   ├── config.py                  # all simulation settings (true Vmax, Km, Ki, noise, seed)
│   ├── enzyme_kinetics.py         # models, fitting, error metrics, classifier
│   ├── generate_data.py           # step 1: data simulation
│   ├── run_analysis.py            # steps 2-6: fitting, classification, figures
│   └── monte_carlo.py             # robustness test (1000 simulated experiments)
├── results/
│   ├── summary_table.csv          # main results table
│   ├── monte_carlo_summary.csv    # Monte Carlo results table
│   ├── analysis_log.txt / monte_carlo_log.txt
│   └── figures/                   # fig1_dashboard, fig2_residuals, fig3_monte_carlo
├── enzyme_kinetics_analysis.ipynb # step-by-step walkthrough of the whole pipeline (with outputs)
├── RESULTS.md                     # Results section of the report
└── requirements.txt
```

## How to run

```bash
pip install -r requirements.txt
python src/generate_data.py      # creates data/enzyme_kinetics_data.csv
python src/run_analysis.py       # creates results/summary_table.csv + fig1, fig2
python src/monte_carlo.py        # creates results/monte_carlo_summary.csv + fig3 (~10 s)
```

Or open **[`enzyme_kinetics_analysis.ipynb`](enzyme_kinetics_analysis.ipynb)** in Jupyter and run all cells: it goes through every step with explanations, tables and figures (the outputs are already saved, so they are also visible directly on GitHub).

All random numbers come from `numpy.random.default_rng` with a fixed seed (`SEED = 42` in `src/config.py`), so the results are fully reproducible.

**Using your own experimental data:** put it in a CSV with the columns `condition, S_uM, v_uM_per_min` (the uninhibited condition must be called `none`) and run
`python src/run_analysis.py path/to/your_data.csv`.

## Packages

| Package | Used for |
|---|---|
| NumPy | substrate grid (`linspace`), noise (`random.normal`), RMSE, R², error propagation |
| SciPy | `optimize.curve_fit` (non-linear least squares), `stats.linregress` (linear regression) |
| pandas | reading/writing CSV, summary tables, `groupby` |
| Matplotlib | all figures |

NumPy and pandas were covered in the course (Weeks 6–10: DataFrames, indexing/filtering, data inspection, basic statistics); Matplotlib is used only to plot these arrays and DataFrames.

**Why SciPy was needed:** the course did not cover curve fitting. Estimating Vmax and Km needs (1) a non-linear least-squares fit of the Michaelis–Menten equation and (2) a linear regression with standard errors for the Lineweaver–Burk line. SciPy is built directly on NumPy arrays, and `curve_fit` and `linregress` do exactly these two jobs. Writing our own optimizer would have been less reliable and outside the scope of the project. SciPy was already part of our approved project proposal.

## Formulas and algorithm

### 1. Michaelis–Menten model

$$v = \frac{V_{max}\,[S]}{K_m + [S]}$$

### 2. Reversible inhibition models

With $\alpha = 1 + [I]/K_i$ (here $[I] = K_i = 10\ \mu M$, so $\alpha = 2$):

| Type | Rate equation | Apparent Vmax | Apparent Km |
|---|---|---|---|
| Competitive | $v = \dfrac{V_{max}[S]}{\alpha K_m + [S]}$ | $V_{max}$ (same) | $\alpha K_m$ (↑) |
| Non-competitive | $v = \dfrac{(V_{max}/\alpha)[S]}{K_m + [S]}$ | $V_{max}/\alpha$ (↓) | $K_m$ (same) |
| Uncompetitive | $v = \dfrac{V_{max}[S]}{K_m + \alpha [S]}$ | $V_{max}/\alpha$ (↓) | $K_m/\alpha$ (↓) |

### 3. Data simulation

Substrate: 12 concentrations, `np.linspace(0.5, 50, 12)` µM, 3 replicates each.
True values: $V_{max} = 100\ \mu M/min$, $K_m = 5\ \mu M$.
Noise (Gaussian): $v_{obs} = v_{true} + \varepsilon,\quad \varepsilon \sim N(0, \sigma^2),\quad \sigma = 0.5 + 0.05\,v_{true}$
(constant instrument error + 5 % proportional error).

### 4. Non-linear least squares (`curve_fit`)

Finds $V_{max}, K_m$ that minimize
$$SS_{res} = \sum_i \left(v_i - \frac{V_{max}[S]_i}{K_m + [S]_i}\right)^2$$
Standard errors: $SE = \sqrt{\mathrm{diag}(\mathrm{pcov})}$ (covariance matrix returned by `curve_fit`).

### 5. Lineweaver–Burk linearization (`linregress`)

$$\frac{1}{v} = \frac{K_m}{V_{max}}\cdot\frac{1}{[S]} + \frac{1}{V_{max}} \quad\Rightarrow\quad y = m x + b$$
$$V_{max} = \frac{1}{b}, \qquad K_m = \frac{m}{b}$$
Error propagation: $SE(V_{max}) = SE(b)/b^2$, $\;SE(K_m) = K_m\sqrt{(SE(m)/m)^2 + (SE(b)/b)^2}$

### 6. Error metrics

Both methods are compared in **velocity space** (the Lineweaver–Burk parameters are put back into the Michaelis–Menten equation), so the comparison is fair:
$$RMSE = \sqrt{\frac{1}{n}\sum (v_i - \hat v_i)^2}, \qquad R^2 = 1 - \frac{\sum (v_i - \hat v_i)^2}{\sum (v_i - \bar v)^2}$$
The R² of the Lineweaver–Burk line in 1/v space is also reported, to show how misleading it can be.

### 7. Inhibition classification

For each parameter $p$ (Vmax, Km) the inhibited value is compared with the baseline:
$$z = \frac{p_{inh} - p_{base}}{\sqrt{SE_{inh}^2 + SE_{base}^2}}$$
A parameter is called **changed** only if $|z| > 2$ (about 95 % confidence) **and** the relative change is larger than 15 %. Then:

| Vmax | Km | Result |
|---|---|---|
| same | ↑ | competitive |
| ↓ | same | non-competitive |
| ↓ | ↓ | uncompetitive |
| same | same | no inhibition |
| other | | mixed |

### 8. Monte Carlo robustness test

The whole experiment (4 conditions × 12 [S] × 3 replicates) is simulated 1000 times with new noise. For each run we record the relative error $100\,(p_{est} - p_{true})/p_{true}$ and whether the classification is correct.

## Data source

The data are **simulated** with `src/generate_data.py` (no external database was used). The kinetic models and parameter definitions follow standard enzyme kinetics references (Michaelis & Menten, 1913; Lineweaver & Burk, 1934). See [data/README.md](data/README.md).

## Results

See [RESULTS.md](RESULTS.md).
