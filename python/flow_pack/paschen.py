# -*- coding: utf-8 -*-
"""Gas breakdown between conductors: Paschen's curve.

V(pd) = B pd / (ln(A pd) - ln(ln(1 + 1/gamma))), and the same curve anchored at a gas's measured
minimum (V_min at (pd)_min). A product cites its own A, B, gamma or minimum for each gas.

From MCS v2's analysis/paschen_conductors.py; tests/test_paschen.py holds each to it.
"""
import math


def townsend(pd, A, B, gamma):
    """Breakdown voltage from the fitted Townsend form; inf on the left branch where it has no solution."""
    den = math.log(A * pd) - math.log(math.log(1.0 + 1.0 / gamma))
    return B * pd / den if den > 0 else math.inf


def fit_minimum(A, B, gamma):
    """(V_min, (pd)_min) of the Townsend form."""
    k = math.log(1.0 + 1.0 / gamma)
    return math.e * B / A * k, math.e * k / A


def reduced(pd, vmin, pdmin):
    """V(pd) on the Townsend form anchored at a measured minimum; inf where pd / (pd)_min <= 1/e."""
    x = pd / pdmin
    return vmin * x / (1.0 + math.log(x)) if x > 1.0 / math.e else math.inf


def lowest_on_span(pd_lo, pd_hi, vmin, pdmin):
    """The lowest breakdown voltage over every pd in [pd_lo, pd_hi], and the pd it is reached at. V is
    monotone either side of its minimum, so it is V_min if (pd)_min lies inside, else the nearer end."""
    if pd_lo <= pdmin <= pd_hi:
        return vmin, pdmin
    pd = pd_lo if pdmin < pd_lo else pd_hi
    return reduced(pd, vmin, pdmin), pd
