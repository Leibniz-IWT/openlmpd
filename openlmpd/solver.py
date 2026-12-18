# SPDX-License-Identifier: MIT
"""Butler equation for liquid alloys with any number of components.

solve_butler(x_bulk, T, db, elements, sigma_params, vol_params) -> (sigma, x_surface)
    x_bulk        mole fractions of the bulk liquid (same order as elements)
    T             temperature in K
    db            pycalphad Database with a LIQUID phase (or an object prepared by
                  benchmark/all_combinations.py for combined binary descriptions)
    elements      element symbols, e.g. ["Al", "Cu"]
    sigma_params  {element: {"sigma_L", "sigma_T", "T_L"}} pure-element surface tension
    vol_params    {element: {"V_L" (cm3/mol), "alpha_m" (1/K), "T_L"}} molar volume
Returns the surface tension in N/m and the surface composition (NaN if no solution).

The partial excess Gibbs energies come from analytical_mu.py (symbolic derivatives of
the LIQUID excess Gibbs energy). Surface excess energy: beta = 0.83 times the bulk value;
molar surface area A_i = 1.091 * N_A^(1/3) * V_i^(2/3). The equal-sigma conditions are
solved by least squares from several start compositions; the best converged solution is kept.
"""
import numpy as np
from scipy.optimize import least_squares

from .analytical_mu import build_mu_functions, R, BETA, L_FACTOR, NA


def molar_surface_area(V_m3mol):
    return L_FACTOR * (NA ** (1 / 3)) * (V_m3mol ** (2 / 3))


def solve_butler(x_bulk, T, db, elements, sigma_params, vol_params):
    N = len(elements)
    x_bulk = np.asarray(x_bulk, dtype=float)
    x_bulk = np.clip(x_bulk, 1e-12, 1 - 1e-12)
    x_bulk = x_bulk / np.sum(x_bulk)

    sigma_i = np.array([
        sigma_params[e]['sigma_L']
        + sigma_params[e]['sigma_T'] * (T - sigma_params[e]['T_L'])
        for e in elements
    ])

    V_i = np.array([
        vol_params[e]['V_L'] * 1e-6
        * (1 + vol_params[e]['alpha_m'] * (T - vol_params[e]['T_L']))
        for e in elements
    ])
    A_i = np.array([molar_surface_area(v) for v in V_i])

    funcs = build_mu_functions(db, elements)
    comps = funcs['comps']
    compute_mu = funcs['compute_mu']

    G_bulk = compute_mu(x_bulk, T)
    RT = R * T

    def residual(y):
        z = np.append(y, 0.0)
        z = z - z.max()
        x_s = np.exp(z)
        x_s = x_s / x_s.sum()
        x_s = np.clip(x_s, 1e-12, 1 - 1e-12)
        x_s = x_s / x_s.sum()

        G_surf = BETA * compute_mu(x_s, T)

        sig = (sigma_i
               + (RT / A_i) * (np.log(x_s) - np.log(x_bulk))
               + (1.0 / A_i) * (G_surf - G_bulk))
        return sig - sig.mean()

    xb = np.clip(x_bulk, 1e-6, 1 - 1e-6)
    y0 = np.log(xb[:N - 1]) - np.log(xb[N - 1])

    best = None
    starts = [y0]
    low = int(np.argmin(sigma_i))
    for f in (0.4, 0.6, 0.8):
        xg = x_bulk.copy()
        xg[low] = f
        xg = np.clip(xg, 1e-6, 1 - 1e-6)
        xg /= xg.sum()
        starts.append(np.log(xg[:N - 1]) - np.log(xg[N - 1]))

    for ystart in starts:
        try:
            res = least_squares(residual, ystart, method='lm',
                                max_nfev=5000, xtol=1e-12, ftol=1e-12)
        except Exception:
            continue
        if res.success or np.linalg.norm(res.fun) < 1e-4:
            if best is None or np.linalg.norm(res.fun) < np.linalg.norm(best.fun):
                best = res

    if best is None:
        return np.nan, x_bulk

    z = np.append(best.x, 0.0)
    z = z - z.max()
    x_s = np.exp(z)
    x_s = x_s / x_s.sum()
    x_s = np.clip(x_s, 1e-12, 1 - 1e-12)
    x_s = x_s / x_s.sum()

    G_surf = BETA * compute_mu(x_s, T)
    sigma = (sigma_i[0]
             + (RT / A_i[0]) * (np.log(x_s[0]) - np.log(x_bulk[0]))
             + (1.0 / A_i[0]) * (G_surf[0] - G_bulk[0]))

    return sigma, x_s
