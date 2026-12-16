"""
enzyme_kinetics.py
==================
Core functions of the "Automated Enzyme Kinetics Modeling and Inhibition Analysis"
project (INF112 / MBG624 - Python - F26, Group 8).

Contents
--------
1. Kinetic models         : Michaelis-Menten and the three reversible inhibition models
2. Data simulation        : noisy velocity data (numpy.linspace + numpy.random.normal)
3. Non-linear fitting     : Vmax and Km with standard errors (scipy.optimize.curve_fit)
4. Linearization          : Lineweaver-Burk (1/v vs 1/[S]) with scipy.stats.linregress
5. Error analysis         : residuals, RMSE and R^2 (numpy)
6. Inhibition classifier  : competitive / non-competitive / uncompetitive / mixed

Only NumPy, SciPy, pandas and Matplotlib are used (course packages).
"""

import numpy as np
from scipy.optimize import curve_fit
from scipy.stats import linregress


# ---------------------------------------------------------------------------
# 1. Kinetic models
# ---------------------------------------------------------------------------
def michaelis_menten(S, Vmax, Km):
    """Michaelis-Menten equation:  v = Vmax * [S] / (Km + [S])"""
    return Vmax * S / (Km + S)


def inhibited_velocity(S, Vmax, Km, I, Ki, mode):
    """
    Velocity in the presence of a reversible inhibitor.

    alpha = 1 + [I]/Ki   (inhibitor binds free enzyme, E)
    alpha'= 1 + [I]/Ki'  (inhibitor binds enzyme-substrate complex, ES)
    Here Ki' is taken equal to Ki for simplicity.

    competitive     : v = Vmax*S / (alpha*Km + S)          -> Km_app = alpha*Km , Vmax_app = Vmax
    non-competitive : v = (Vmax/alpha)*S / (Km + S)         -> Km_app = Km       , Vmax_app = Vmax/alpha
    uncompetitive   : v = Vmax*S / (Km + alpha'*S)          -> Km_app = Km/alpha', Vmax_app = Vmax/alpha'
    """
    alpha = 1.0 + I / Ki
    if mode == "competitive":
        return Vmax * S / (alpha * Km + S)
    if mode == "non-competitive":
        return (Vmax / alpha) * S / (Km + S)
    if mode == "uncompetitive":
        return Vmax * S / (Km + alpha * S)
    if mode == "none":
        return michaelis_menten(S, Vmax, Km)
    raise ValueError(f"Unknown inhibition mode: {mode}")


# ---------------------------------------------------------------------------
# 2. Data simulation
# ---------------------------------------------------------------------------
def simulate_condition(S, Vmax, Km, I, Ki, mode, n_rep, noise_abs, noise_rel, rng):
    """
    Generate noisy initial-velocity data for one condition.

    Noise model (Gaussian, numpy.random.normal):
        sigma(v) = noise_abs + noise_rel * v_true
    i.e. a constant instrument error plus an error proportional to the signal.
    Returns arrays (S_all, v_all) with n_rep replicates for every [S].
    """
    v_true = inhibited_velocity(S, Vmax, Km, I, Ki, mode)
    S_all = np.tile(S, n_rep)
    v_true_all = np.tile(v_true, n_rep)
    sigma = noise_abs + noise_rel * v_true_all
    v_obs = v_true_all + rng.normal(0.0, sigma)
    # a measured rate cannot be <= 0; keep a tiny positive floor so 1/v exists
    v_obs = np.clip(v_obs, 1e-3, None)
    return S_all, v_obs


# ---------------------------------------------------------------------------
# 3. Non-linear Michaelis-Menten fit
# ---------------------------------------------------------------------------
def fit_michaelis_menten(S, v):
    """
    Least-squares fit of v = Vmax*S/(Km+S) with scipy.optimize.curve_fit.

    Standard errors come from the diagonal of the covariance matrix:
        SE = sqrt(diag(pcov))
    Returns dict with Vmax, Km, their SE and the predicted velocities.
    """
    p0 = [np.max(v), np.median(S)]                      # initial guess
    popt, pcov = curve_fit(michaelis_menten, S, v, p0=p0,
                           bounds=([0, 0], [np.inf, np.inf]), maxfev=10000)
    perr = np.sqrt(np.diag(pcov))
    return {"Vmax": popt[0], "Km": popt[1],
            "Vmax_SE": perr[0], "Km_SE": perr[1],
            "v_pred": michaelis_menten(S, *popt)}


# ---------------------------------------------------------------------------
# 4. Lineweaver-Burk linearization
# ---------------------------------------------------------------------------
def fit_lineweaver_burk(S, v):
    """
    Lineweaver-Burk (double reciprocal) form:
        1/v = (Km/Vmax) * (1/[S]) + 1/Vmax
    A straight line y = m*x + b with x = 1/[S], y = 1/v, so
        Vmax = 1/b ,  Km = m/b
    SE propagation (first order, covariance neglected):
        SE(Vmax) = SE(b) / b^2
        SE(Km)   = Km * sqrt( (SE(m)/m)^2 + (SE(b)/b)^2 )
    """
    x, y = 1.0 / S, 1.0 / v
    res = linregress(x, y)
    m, b = res.slope, res.intercept
    Vmax = 1.0 / b
    Km = m / b
    Vmax_SE = res.intercept_stderr / b ** 2
    Km_SE = abs(Km) * np.sqrt((res.stderr / m) ** 2 + (res.intercept_stderr / b) ** 2)
    return {"Vmax": Vmax, "Km": Km, "Vmax_SE": Vmax_SE, "Km_SE": Km_SE,
            "slope": m, "intercept": b,
            "R2_reciprocal": res.rvalue ** 2,          # R^2 in 1/v space
            "v_pred": michaelis_menten(S, Vmax, Km)}  # back-transformed to v space


# ---------------------------------------------------------------------------
# 5. Error analysis
# ---------------------------------------------------------------------------
def rmse(y_obs, y_pred):
    """RMSE = sqrt( mean( (y_obs - y_pred)^2 ) )"""
    return float(np.sqrt(np.mean((y_obs - y_pred) ** 2)))


def r_squared(y_obs, y_pred):
    """R^2 = 1 - SS_res/SS_tot ,  SS_res = sum (y - y_hat)^2 ,  SS_tot = sum (y - y_mean)^2"""
    ss_res = np.sum((y_obs - y_pred) ** 2)
    ss_tot = np.sum((y_obs - np.mean(y_obs)) ** 2)
    return float(1.0 - ss_res / ss_tot)


# ---------------------------------------------------------------------------
# 6. Inhibition classification
# ---------------------------------------------------------------------------
def _change(p_inh, p_base, se_inh, se_base, rel_tol, z_crit):
    """
    Decide whether a parameter went 'up', 'down' or stayed 'same'.
    A change is accepted only if it is BOTH
      - statistically significant : |z| > z_crit,  z = (p_inh - p_base)/sqrt(SE_inh^2 + SE_base^2)
      - practically relevant      : |p_inh/p_base - 1| > rel_tol
    """
    z = (p_inh - p_base) / np.sqrt(se_inh ** 2 + se_base ** 2)
    ratio = p_inh / p_base
    if abs(z) > z_crit and abs(ratio - 1.0) > rel_tol:
        return "up" if ratio > 1 else "down"
    return "same"


def classify_inhibition(base, inh, rel_tol=0.15, z_crit=2.0):
    """
    Rule table (changes of apparent parameters relative to the baseline):

        Vmax_app   Km_app    ->  inhibition type
        same       up        ->  Competitive
        down       same      ->  Non-competitive
        down       down      ->  Uncompetitive
        same       same      ->  No inhibition
        anything else        ->  Mixed / unclear
    """
    dV = _change(inh["Vmax"], base["Vmax"], inh["Vmax_SE"], base["Vmax_SE"], rel_tol, z_crit)
    dK = _change(inh["Km"], base["Km"], inh["Km_SE"], base["Km_SE"], rel_tol, z_crit)
    table = {("same", "up"): "competitive",
             ("down", "same"): "non-competitive",
             ("down", "down"): "uncompetitive",
             ("same", "same"): "none"}
    return table.get((dV, dK), "mixed"), dV, dK
