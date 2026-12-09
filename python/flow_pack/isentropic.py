# -*- coding: utf-8 -*-
"""Isentropic, one-dimensional flow of a perfect gas: the choked throat and the nozzle's Mach number.

choked_k is the mass flux of a sonic throat per unit stagnation pressure, kg/s per (Pa m2):
mdot = Cd A P0 choked_k(gamma, Rs, T0). A product converts it to its own units (SLPM per Torr mm2,
a volumetric speed) with its own standard-condition table.

From MCS v2's analysis/nozzle_gas_dynamics.py (area_ratio, mach_from_area_ratio, p0_over_p,
t0_over_t, and the factor in f_choked); tests/test_isentropic.py holds each to it.
"""
import math


def choked_k(gam, Rs, T0):
    """sqrt(gamma / (Rs T0)) (2 / (gamma + 1))^((gamma + 1) / (2 (gamma - 1))): kg/s per (Pa m2)."""
    return math.sqrt(gam / (Rs * T0)) * (2.0 / (gam + 1.0)) ** ((gam + 1.0) / (2.0 * (gam - 1.0)))


def area(d):
    """A round throat's area, in the square of d's unit."""
    return math.pi * d ** 2 / 4.0


def area_ratio(M: float, gam: float) -> float:
    """A/A* for isentropic flow at Mach M."""
    e = (gam + 1.0) / (2.0 * (gam - 1.0))
    return (1.0 / M) * ((2.0 / (gam + 1.0)) * (1.0 + 0.5 * (gam - 1.0) * M * M)) ** e


def mach_from_area_ratio(ar: float, gam: float, supersonic=True) -> float:
    """Invert A/A* by bisection: the supersonic root (1 to 30) or the subsonic one (1e-4 to 1)."""
    lo, hi = (1.0, 30.0) if supersonic else (1e-4, 1.0)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        v = area_ratio(mid, gam)
        if supersonic:
            if v < ar:
                lo = mid
            else:
                hi = mid
        else:
            if v > ar:
                lo = mid
            else:
                hi = mid
    return 0.5 * (lo + hi)


def p0_over_p(M: float, gam: float) -> float:
    return (1.0 + 0.5 * (gam - 1.0) * M * M) ** (gam / (gam - 1.0))


def t0_over_t(M: float, gam: float) -> float:
    return 1.0 + 0.5 * (gam - 1.0) * M * M
