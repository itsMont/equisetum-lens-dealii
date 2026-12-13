"""Analytical and semi-analytical reference solutions used to check the
deal.II programs. Everything here is independent of the C++ code, so an
agreement between the two is a genuine verification.

Contents
--------
* linear_series(Z, T, ...)       exact solution of step 1 (Fourier series)
* kelvin_suction(RH)             humidity -> suction (Pa)
"""
import math

import numpy as np


# ----------------------------------------------------------------------
# Step 1
# ----------------------------------------------------------------------
def linear_series(Z, T, Phi_star, Phi_1, D=1.0, n_terms=2000):
    Z = np.asarray(Z, dtype=float)
    if T <= 0:
        return np.where(Z < 1, Phi_star, Phi_1)
    s = np.zeros_like(Z)
    for k in range(n_terms):
        m = (2 * k + 1) * math.pi / 2
        decay = math.exp(-m * m * D * T)
        if decay < 1e-18:
            break
        s += (-1) ** k * 2 / m * np.cos(m * Z) * decay
    return Phi_1 + (Phi_star - Phi_1) * s


# ----------------------------------------------------------------------
# Humidity
# ----------------------------------------------------------------------
def kelvin_suction(RH, T=293.0):
    return -(8.314 * T / 1.8e-5) * math.log(RH)
