"""Verbatim excerpts of MCS v2 functions pack-flow is held to (code only; MCS's design data is left out).

Source: MDGammage/mcs-v2, commit in SOURCE_COMMIT. Each block names its file.
"""
import math


# analysis/nozzle_gas_dynamics.py
def area_ratio(M: float, gam: float) -> float:
    """A/A* for isentropic flow at Mach M."""
    e = (gam + 1.0) / (2.0 * (gam - 1.0))
    return (1.0 / M) * ((2.0 / (gam + 1.0)) * (1.0 + 0.5 * (gam - 1.0) * M * M)) ** e


# analysis/nozzle_gas_dynamics.py
def mach_from_area_ratio(ar: float, gam: float, supersonic=True) -> float:
    """Invert A/A* by bisection."""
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


# analysis/nozzle_gas_dynamics.py
def p0_over_p(M: float, gam: float) -> float:
    return (1.0 + 0.5 * (gam - 1.0) * M * M) ** (gam / (gam - 1.0))


# analysis/nozzle_gas_dynamics.py
def t0_over_t(M: float, gam: float) -> float:
    return 1.0 + 0.5 * (gam - 1.0) * M * M


# analysis/n2_line_sizing.py
def colebrook(re, eps_mm, d_mm):
    """Darcy friction factor. Colebrook-White, iterated; laminar below Re 2300."""
    if re < 2300.0:
        return 64.0 / re
    rel = (eps_mm / d_mm) / 3.7
    f = 0.02
    for _ in range(60):
        f_new = (-2.0 * math.log10(rel + 2.51 / (re * math.sqrt(f)))) ** -2
        if abs(f_new - f) < 1e-12:
            f = f_new
            break
        f = f_new
    return f


# analysis/paschen_conductors.py
def townsend(pd, A, B, gamma):
    """Breakdown voltage from the fitted Townsend form; inf on the left branch where it has no solution."""
    den = math.log(A * pd) - math.log(math.log(1.0 + 1.0 / gamma))
    return B * pd / den if den > 0 else math.inf


# analysis/paschen_conductors.py
def fit_minimum(A, B, gamma):
    k = math.log(1.0 + 1.0 / gamma)
    return math.e * B / A * k, math.e * k / A


# The kernels below are written in MCS with the product's own gas tables (GAS, MU, M, LAM760, ...).
# Each is copied here with the table lookup replaced by a parameter; the expression is MCS's, character
# for character, so the floats are the same.

# analysis/nozzle_gas_dynamics.py f_choked, analysis/choked_flow_envelope.py slpm_per_torr,
# analysis/vacuum_sizing.py choked_orifice_speed_lps
def choked_k(gam, Rs, T0):
    return math.sqrt(gam / (Rs * T0)) * (2.0 / (gam + 1.0)) ** ((gam + 1.0) / (2.0 * (gam - 1.0)))


# analysis/capture_foreline_vent.py cunningham (kn worked out by the caller), vacuum_sizing.py cunningham
def cunningham_of_kn(kn):
    return 1 + kn * (1.257 + 0.4 * math.exp(-1.1 / kn))


# analysis/capture_foreline_vent.py tau_p
def tau_p_cfv(d, rho_p, cc, mu):
    return rho_p * d * d * cc / (18 * mu)


# analysis/cyclone_array.py lam_kt (p in Torr; TORR = 133.322 Pa)
def lam_kt(mu, p, T0, M, R_U=8.31446, TORR=133.322):
    return mu / (p * TORR) * math.sqrt(math.pi * R_U * T0 / (2 * M))


# analysis/vacuum_sizing.py c_viscous_long_tube
def c_viscous_long_tube(d_cm, L_cm, p_avg_torr, mu):
    c_air = 182.0 * d_cm ** 4 * p_avg_torr / L_cm
    return c_air * (1.82e-5 / mu)


# analysis/paschen_conductors.py reduced (MIN[gas][:2] passed in)
def reduced(pd, vmin, pdmin):
    x = pd / pdmin
    return vmin * x / (1.0 + math.log(x)) if x > 1.0 / math.e else math.inf
