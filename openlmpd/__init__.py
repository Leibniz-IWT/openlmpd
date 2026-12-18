# SPDX-License-Identifier: MIT
"""OpenLMPD: Open Liquid Metals Property Database, and Butler-equation surface tension of
liquid alloys from CALPHAD databases.

Modules
-------
api             simple interface: read OpenLMPD, Butler calculation (start here)
data_loader     reading OpenLMPD JSON files (surface tension, molar volume)
pure_reference  selection rule for pure-element surface tensions
analytical_mu   symbolic partial excess Gibbs energies from a TDB (pycalphad/sympy)
solver          Butler equation for n components (analytical chemical potentials)
surface_tension Butler equation for binaries (numerical, pycalphad.calculate)
"""
