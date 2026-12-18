# SPDX-License-Identifier: MIT
"""Butler equation for binary liquid alloys (numerical variant).

solve_butler_binary(...) evaluates the Gibbs energy of the liquid with
pycalphad.calculate on a composition grid, derives the partial excess Gibbs energies
from spline interpolation and solves the Butler equation for the surface composition
with a root finder. Used by benchmark/evaluate_all.py for the binary screening;
the multicomponent steps use the analytical solver in solver.py.
"""
import numpy as np
from scipy.interpolate import UnivariateSpline
from scipy.optimize import root_scalar
from pycalphad import calculate

R = 8.314
NA = 6.02214076e23
BETA = 0.83
L_FACTOR = 1.091


def molar_surface_area(V_m3mol):
    return L_FACTOR * (NA ** (1 / 3)) * (V_m3mol ** (2 / 3))


def _build_excess_interpolators(db, comps, T, n_points=201):
    comps_upper = [c.upper() for c in comps]
    calc = calculate(db, comps_upper, "LIQUID", T=T, P=101325, output="GM")
    x_raw = calc.X.sel(component=comps_upper[0]).values.flatten()
    gm_raw = calc.GM.values.flatten()

    idx = np.argsort(x_raw)
    x_grid = x_raw[idx]
    gm_grid = gm_raw[idx]

    mask = np.ones(len(x_grid), dtype=bool)
    for i in range(1, len(x_grid)):
        if abs(x_grid[i] - x_grid[i - 1]) < 1e-14:
            mask[i] = False
    x_grid = x_grid[mask]
    gm_grid = gm_grid[mask]

    spl = UnivariateSpline(x_grid, gm_grid, s=0, k=3)
    dspl = spl.derivative()

    x_fine = np.linspace(0, 1, n_points)
    gm_fine = spl(x_fine)
    dgm_fine = dspl(x_fine)

    mu_0 = np.zeros(2)
    mu_0[0] = gm_fine[-1]
    mu_0[1] = gm_fine[0]

    RT = R * T

    def partial_excess(x_A):
        x_A = np.clip(x_A, 1e-12, 1 - 1e-12)
        x_B = 1 - x_A

        gm_val = float(spl(x_A))
        dgm_val = float(dspl(x_A))

        mu_A = gm_val + x_B * dgm_val
        mu_B = gm_val - x_A * dgm_val

        gE_A = mu_A - mu_0[0] - RT * np.log(x_A)
        gE_B = mu_B - mu_0[1] - RT * np.log(x_B)
        return np.array([gE_A, gE_B])

    return partial_excess


def solve_butler_binary(
    x_bulk_A, T, db, elements, sigma_params, vol_params
):
    EPS = 1e-12
    if x_bulk_A <= EPS:
        sigma = (
            sigma_params[elements[1]]["sigma_L"]
            + sigma_params[elements[1]]["sigma_T"] * (T - sigma_params[elements[1]]["T_L"])
        )
        return sigma, np.array([EPS, 1.0 - EPS])
    if x_bulk_A >= 1.0 - EPS:
        sigma = (
            sigma_params[elements[0]]["sigma_L"]
            + sigma_params[elements[0]]["sigma_T"] * (T - sigma_params[elements[0]]["T_L"])
        )
        return sigma, np.array([1.0 - EPS, EPS])

    x_bulk = np.array([x_bulk_A, 1.0 - x_bulk_A])

    sigma_i = np.array([
        sigma_params[e]["sigma_L"]
        + sigma_params[e]["sigma_T"] * (T - sigma_params[e]["T_L"])
        for e in elements
    ])

    V_i = np.array([
        vol_params[e]["V_L"] * 1e-6
        * (1 + vol_params[e]["alpha_m"] * (T - vol_params[e]["T_L"]))
        for e in elements
    ])

    A_i = np.array([molar_surface_area(v) for v in V_i])

    partial_excess_func = _build_excess_interpolators(db, elements, T)
    G_bulk = partial_excess_func(x_bulk_A)

    RT = R * T

    def residual(x_A_s):
        x_A_s = np.clip(x_A_s, EPS, 1.0 - EPS)
        x_B_s = 1.0 - x_A_s

        G_surf = partial_excess_func(x_A_s)
        G_surf_scaled = BETA * G_surf

        RHS_A = (
            sigma_i[0]
            + (RT / A_i[0]) * (np.log(x_A_s) - np.log(x_bulk[0]))
            + (1.0 / A_i[0]) * (G_surf_scaled[0] - G_bulk[0])
        )

        RHS_B = (
            sigma_i[1]
            + (RT / A_i[1]) * (np.log(x_B_s) - np.log(x_bulk[1]))
            + (1.0 / A_i[1]) * (G_surf_scaled[1] - G_bulk[1])
        )

        return RHS_A - RHS_B

    bracket = [EPS, 1.0 - EPS]
    try:
        sol = root_scalar(residual, bracket=bracket, method="bisect", maxiter=200)
    except ValueError:
        bracket = [EPS, 0.5]
        try:
            sol = root_scalar(residual, bracket=bracket, method="bisect", maxiter=200)
        except ValueError:
            bracket = [0.5, 1.0 - EPS]
            sol = root_scalar(residual, bracket=bracket, method="bisect", maxiter=200)

    x_A_s = sol.root
    x_B_s = 1.0 - x_A_s

    G_surf = partial_excess_func(x_A_s)
    G_surf_scaled = BETA * G_surf

    sigma = (
        sigma_i[0]
        + (RT / A_i[0]) * (np.log(x_A_s) - np.log(x_bulk[0]))
        + (1.0 / A_i[0]) * (G_surf_scaled[0] - G_bulk[0])
    )

    x_surface = np.array([x_A_s, x_B_s])
    return sigma, x_surface
