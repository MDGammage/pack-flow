# -*- coding: utf-8 -*-
"""Pipes and vacuum lines: friction in a pressurised line, conductance of a vacuum line.

From MCS v2's analysis/n2_line_sizing.py (colebrook) and analysis/vacuum_sizing.py (the long-tube
viscous conductance); tests/test_lines.py holds each to them.
"""
import math

MU_AIR = 1.82e-5     # Pa s, the air viscosity the classic 182 d^4 P / L form assumes


def colebrook(re, eps, d):
    """Darcy friction factor: 64 / Re below Re 2300, else Colebrook-White iterated from 0.02.
    eps and d in one unit."""
    if re < 2300.0:
        return 64.0 / re
    rel = (eps / d) / 3.7
    f = 0.02
    for _ in range(60):
        f_new = (-2.0 * math.log10(rel + 2.51 / (re * math.sqrt(f)))) ** -2
        if abs(f_new - f) < 1e-12:
            f = f_new
            break
        f = f_new
    return f


def reynolds(rho, v, d, mu):
    return rho * v * d / mu


def c_viscous_long_tube(d_cm, L_cm, p_avg_torr, mu):
    """Viscous (Poiseuille) conductance of a long round tube, L/s: 182 d^4 P / L for air (cm, Torr),
    scaled by the air viscosity over the gas's. Valid where the line is long against its bore and
    the flow is laminar and viscous (Kn < 0.01)."""
    c_air = 182.0 * d_cm ** 4 * p_avg_torr / L_cm
    return c_air * (MU_AIR / mu)


def series(*conductances):
    """Conductances (or speeds) in series: 1 / sum(1 / C)."""
    return 1.0 / sum(1.0 / c for c in conductances)
