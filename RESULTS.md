# 1.3 Results

All results below were produced from the simulated dataset [`data/enzyme_kinetics_data.csv`](data/enzyme_kinetics_data.csv) (true values: Vmax = 100 µM/min, Km = 5 µM, [I] = Ki = 10 µM, so α = 2). Every number can be reproduced by running the three scripts in [`src/`](src/) in order.

## 1.3.1 Kinetic parameters estimated by the two methods

Code: [`src/run_analysis.py`](src/run_analysis.py) · Output: [`results/summary_table.csv`](results/summary_table.csv)

**Table 1.** Apparent kinetic parameters (± standard error), goodness of fit and predicted inhibition type for each condition. NLS = non-linear Michaelis–Menten fit (`curve_fit`); LB = Lineweaver–Burk fit (`linregress`). R² and RMSE are calculated in velocity space; "R² (1/v)" is the R² of the Lineweaver–Burk straight line.

| Condition | Expected Vmax / Km | Method | Vmax_app (µM/min) | Km_app (µM) | R² | RMSE (µM/min) | R² (1/v) | Predicted type |
|---|---|---|---|---|---|---|---|---|
| No inhibitor | 100 / 5.0 | NLS | 100.74 ± 1.69 | 5.07 ± 0.43 | 0.974 | 3.72 | – | baseline |
| | | LB | 100.38 ± 2.26 | 5.04 ± 0.12 | 0.974 | 3.72 | 0.998 | baseline |
| Competitive | 100 / 10.0 | NLS | 99.87 ± 1.93 | 9.93 ± 0.68 | 0.985 | 2.85 | – | **competitive ✓** |
| | | LB | 105.33 ± 23.74 | 11.57 ± 2.64 | 0.981 | 3.15 | 0.963 | **competitive ✓** |
| Non-competitive | 50 / 5.0 | NLS | 48.71 ± 0.69 | 4.55 ± 0.35 | 0.980 | 1.60 | – | **non-competitive ✓** |
| | | LB | 53.20 ± 1.61 | 6.66 ± 0.21 | 0.959 | 2.31 | 0.998 | **mixed ✗** |
| Uncompetitive | 50 / 2.5 | NLS | 50.16 ± 0.98 | 2.60 ± 0.38 | 0.931 | 2.92 | – | **uncompetitive ✓** |
| | | LB | 49.50 ± 1.65 | 2.45 ± 0.10 | 0.930 | 2.94 | 0.982 | **uncompetitive ✓** |

Main observations:

- **The non-linear fit recovered all parameters close to the true values.** The largest deviation was in Km of the non-competitive condition (4.55 vs 5.0 µM, −9 %), and every true value was inside or close to ±2 SE of the estimate.
- **The non-linear fit classified all three inhibition types correctly.** Lineweaver–Burk classified the non-competitive condition as **mixed**, because its Km came out as 6.66 µM (+33 % instead of no change).
- **Lineweaver–Burk gave a very uncertain Vmax for competitive inhibition** (105.3 ± 23.7 µM/min; SE about 12× larger than the non-linear fit).
- **The R² of the Lineweaver–Burk line is misleading.** In 1/v space it was 0.998 for the non-competitive data, which looks like an almost perfect fit, yet when the same parameters are put back into the Michaelis–Menten equation the fit is the worst of all (R² = 0.959, RMSE 2.31 vs 1.60 µM/min for NLS).
- **The standard errors from Lineweaver–Burk are too small.** For example, the baseline Km has SE = 0.12 µM with LB but 0.43 µM with NLS. The Monte Carlo test (Section 1.3.3) shows that the real spread of the Km estimate is similar for both methods, so the LB error bars underestimate the true uncertainty by roughly 3–4×.

## 1.3.2 Visual comparison of the fits

Code: [`src/run_analysis.py`](src/run_analysis.py) (`plot_dashboard`, `plot_residuals`)

![Figure 1](results/figures/fig1_dashboard.png)

**Figure 1.** (A) Michaelis–Menten plot of the simulated data with the non-linear fit (solid line) and the Lineweaver–Burk parameters drawn as a Michaelis–Menten curve (dashed line). (B) Lineweaver–Burk plot (1/v vs 1/[S]) with the fitted straight lines extended to the negative x-axis. (C) RMSE of each method in velocity space.

- In panel A the solid and dashed curves are almost the same for the baseline and the uncompetitive condition, but they clearly separate for the competitive and non-competitive conditions at high [S], which is where Vmax is determined.
- Panel B shows the expected inhibition patterns: the competitive line meets the baseline line near the y-axis (same Vmax), the uncompetitive line is almost parallel to the baseline, and the non-competitive line should cross the baseline on the x-axis. Panel B also shows why the method is sensitive: the 3 points at the lowest substrate concentration (1/[S] = 2 µM⁻¹) lie far to the right and are spread widely in the y-direction, so they strongly control the slope, while the other 9 concentrations are crowded near the origin.
- Panel C: the non-linear fit had an equal or lower RMSE in every condition. The biggest difference was for non-competitive inhibition (1.60 vs 2.31 µM/min, 44 % higher error for LB).

![Figure 2](results/figures/fig2_residuals.png)

**Figure 2.** Residuals (v_obs − v_pred) of both methods for each condition.

The residuals of the non-linear fit are scattered around zero with no clear trend. The Lineweaver–Burk residuals show a systematic pattern in the competitive and non-competitive conditions: positive at low/middle [S] and more negative at high [S], meaning that the LB curve is pulled toward the low-[S] points.

## 1.3.3 Robustness test – 1000 simulated experiments

Code: [`src/monte_carlo.py`](src/monte_carlo.py) · Output: [`results/monte_carlo_summary.csv`](results/monte_carlo_summary.csv), [`results/monte_carlo_log.txt`](results/monte_carlo_log.txt)

A single dataset can be lucky or unlucky, so the whole experiment was repeated 1000 times with new random noise.

**Table 2.** Median relative error (bias), interquartile range (IQR, spread) of the estimates and classification accuracy over 1000 simulated experiments.

| Condition | Method | Vmax bias (%) | Vmax IQR (%) | Km bias (%) | Km IQR (%) | Correctly classified (%) |
|---|---|---|---|---|---|---|
| No inhibitor | NLS | −0.02 | 2.64 | 0.13 | 11.74 | – |
| | LB | −0.44 | 3.03 | −0.31 | 11.99 | – |
| Competitive | NLS | −0.16 | 3.52 | −0.63 | 10.90 | **99.9** |
| | LB | 0.41 | 8.38 | 1.75 | 22.56 | **89.8** |
| Non-competitive | NLS | 0.05 | 2.73 | −0.15 | 12.39 | **97.6** |
| | LB | 0.31 | 4.93 | 2.96 | 19.60 | **79.7** |
| Uncompetitive | NLS | −0.04 | 2.21 | −0.16 | 13.73 | **99.9** |
| | LB | −0.29 | 2.16 | 0.83 | 11.97 | **100.0** |

![Figure 3](results/figures/fig3_monte_carlo.png)

**Figure 3.** Monte Carlo results. (A, B) Distribution of the relative error of Vmax and Km (boxes: 25th–75th percentile, line: median, whiskers: 1.5 × IQR; outliers not shown). (C) Percentage of the 1000 experiments in which the inhibition type was classified correctly.

- **Both methods are almost unbiased on average** (median errors < 3 %), but **Lineweaver–Burk is much less precise** for the competitive and non-competitive conditions: the spread of Vmax is 2.4× (competitive) and 1.8× (non-competitive) larger, and the spread of Km is 2.1× and 1.6× larger.
- **Classification accuracy:** NLS 97.6–99.9 %, LB 79.7–100 %. LB failed in 1 out of 10 competitive experiments and in 1 out of 5 non-competitive experiments.
- **Types of LB errors:** for competitive inhibition, 99 of the 102 wrong LB results were "no inhibition" – the LB standard errors were so large that the Km increase was not significant. For non-competitive inhibition the wrong LB results were "mixed" (114) or "uncompetitive" (88), because LB often found a false change in Km.
- **Uncompetitive inhibition was the one case where LB was as good as NLS** (100 % vs 99.9 %, and a slightly smaller Km spread, 12.0 % vs 13.7 %). Here Vmax and Km both drop by the same factor, so the line only shifts upward without changing slope, and the error of the LB fit has less effect on the decision.
- The non-linear fit had its lowest accuracy for non-competitive inhibition (97.6 %; 15 "uncompetitive" and 9 "mixed"), because a small random drop in Km can occasionally pass the significance test.

## 1.3.4 Summary of results

1. The non-linear Michaelis–Menten fit gave accurate Vmax and Km values and realistic standard errors in every condition.
2. Lineweaver–Burk gave a high R² in 1/v space even when the fit in normal velocity space was worse, so a high LB R² is not proof of a good fit.
3. The automatic classifier using the non-linear parameters was correct in ≥ 97.6 % of 1000 simulated experiments for all three inhibition types; with Lineweaver–Burk parameters the accuracy dropped to 89.8 % (competitive) and 79.7 % (non-competitive).
