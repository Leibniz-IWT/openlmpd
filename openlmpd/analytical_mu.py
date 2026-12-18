# SPDX-License-Identifier: MIT
"""Partial molar excess Gibbs energies of the LIQUID phase from a TDB file.

build_mu_functions(db, elements) takes the excess Gibbs energy of the liquid from
pycalphad (Model(...).models["xsmix"]), differentiates it symbolically with sympy and
returns fast numerical functions for the partial excess Gibbs energies at any
composition and temperature. Results are cached per database and element set.
Requires pycalphad 0.9.x (later versions changed the symbolic model interface).
"""
import numpy as np
from sympy import diff, lambdify
from pycalphad import Database, Model, variables as v

R = 8.314
NA = 6.02214076e23
BETA = 0.83
L_FACTOR = 1.091

_factory_cache = {}


def _system_key(db, elements):
    return (tuple(sorted(e.upper() for e in elements)), id(db))


def build_mu_functions(db, elements):
    key = _system_key(db, elements)
    if key in _factory_cache:
        return _factory_cache[key]

    comps = [e.upper() for e in elements]
    N = len(comps)
    if N < 2:
        raise ValueError("Need at least 2 elements")

    mod = Model(db, comps, 'LIQUID')
    gE_sym = mod.models['xsmix']

    Y_vars = [v.Y('LIQUID', 0, c) for c in comps]

    Y_last = Y_vars[-1]
    Y_indep = Y_vars[:-1]
    gE_sub = gE_sym.subs({Y_last: 1 - sum(Y_indep)})

    dgE = [diff(gE_sub, Yv) for Yv in Y_indep]
    dot = sum(Yv * dg for Yv, dg in zip(Y_indep, dgE))

    mu_exprs = {}
    for i, c in enumerate(comps):
        if i < N - 1:
            mu_exprs[c] = gE_sub + dgE[i] - dot
        else:
            mu_exprs[c] = gE_sub - dot

    gE_func = lambdify([v.T] + Y_indep, gE_sub, 'numpy')

    mu_funcs = {}
    for c, expr in mu_exprs.items():
        mu_funcs[c] = lambdify([v.T] + Y_indep, expr, 'numpy')

    def _args_from_x(x, T):
        x = np.asarray(x, dtype=float)
        x = np.clip(x, 1e-300, 1.0)
        x = x / x.sum()
        return [float(T)] + [float(x[i]) for i in range(N - 1)]

    def compute_mu(x, T):
        args = _args_from_x(x, T)
        return np.array([float(mu_funcs[c](*args)) for c in comps])

    def compute_gE(x, T):
        args = _args_from_x(x, T)
        return float(gE_func(*args))

    result = {
        'comps': comps,
        'compute_mu': compute_mu,
        'compute_gE': compute_gE,
    }
    _factory_cache[key] = result
    return result
