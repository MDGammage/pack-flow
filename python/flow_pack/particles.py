# -*- coding: utf-8 -*-
"""A particle in a rarefied gas: the mean free path, the slip correction and the relaxation time.

SI throughout except where a name says otherwise. Below ~10 Torr the mean free path is microns, so a
sub-micron particle is deep in the slip regime (Kn >> 1) and its relaxation time grows ~1/P: that is
why an inertial trap still works at 1 Torr and a cyclone sized by atmospheric correlations does not.

From MCS v2's analysis/vacuum_sizing.py, capture_foreline_vent.py and cyclone_array.py (the slip
correction, the relaxation time and the kinetic-theory mean free path); tests/test_particles.py holds
each to them.
"""
import math

R_U = 8.31446          # J/(mol K)


def mean_free_path(mu, p_pa, T, M, R=R_U):
    """Kinetic-theory mean free path, m: lambda = mu / P sqrt(pi R T / 2M). M in kg/mol."""
    return mu / p_pa * math.sqrt(math.pi * R * T / (2 * M))


def knudsen(lam, d):
    """Particle Knudsen number 2 lambda / d (lambda and d in one unit)."""
    return 2 * lam / d


def cunningham(kn):
    """Cunningham slip correction at particle Knudsen number kn (Davies' coefficients 1.257, 0.4, 1.1)."""
    return 1 + kn * (1.257 + 0.4 * math.exp(-1.1 / kn))


def relaxation_time(d, rho_p, cc, mu):
    """Stokes relaxation time, s: rho_p d^2 Cc / (18 mu). The stopping distance is tau u."""
    return rho_p * d * d * cc / (18 * mu)


def diameter_for(tau_target, tau_of_d, lo=1e-9, hi=1e-2, n=200):
    """The smallest diameter, m, whose relaxation time tau_of_d(d) reaches tau_target (geometric
    bisection between lo and hi)."""
    for _ in range(n):
        mid = math.sqrt(lo * hi)
        if tau_of_d(mid) >= tau_target:
            hi = mid
        else:
            lo = mid
    return hi
