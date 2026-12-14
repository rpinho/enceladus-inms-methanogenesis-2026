"""E2: Gibbs energy of hydrogenotrophic methanogenesis CO2(aq) + 4 H2(aq) -> CH4(aq) + 2 H2O(l).

Standard-state data (25 C, 1 bar, aqueous species at 1 molal; Shock & Helgeson / SUPCRT92
values as tabulated in e.g. Amend & Shock 2001, Table 3, kJ/mol):
                 dGf        dHf
  CO2(aq)     -385.974   -413.798
  H2(aq)        17.723     -4.180
  CH4(aq)      -34.451    -87.906
  H2O(l)      -237.183   -285.838
Temperature dependence: Gibbs-Helmholtz with constant dH (van 't Hoff); over 273-363 K the
neglected dCp term is a few kJ/mol and is carried as an extra systematic (uniform +/- 5 kJ/mol).
"""
from __future__ import annotations

import numpy as np

R = 8.314462618e-3  # kJ/mol/K
DGF = {"CO2": -385.974, "H2": 17.723, "CH4": -34.451, "H2O": -237.183}
DHF = {"CO2": -413.798, "H2": -4.180, "CH4": -87.906, "H2O": -285.838}
T0 = 298.15


def dG0(T):
    dg = DGF["CH4"] + 2 * DGF["H2O"] - DGF["CO2"] - 4 * DGF["H2"]
    dh = DHF["CH4"] + 2 * DHF["H2O"] - DHF["CO2"] - 4 * DHF["H2"]
    return dh + (dg - dh) * np.asarray(T) / T0


def dG(T, a_ch4, a_co2, a_h2):
    """Gibbs energy (kJ/mol) for the given activities (a_H2O = 1)."""
    return dG0(T) + R * np.asarray(T) * (np.log(a_ch4) - np.log(a_co2) - 4 * np.log(a_h2))


# ---- plume -> ocean activity mappings (FREEZE_AMENDMENTS A1) ----
def carbonate_pK(T):
    """Plummer & Busenberg 1982 (GCA 46:1011) log K for CO2(aq)/HCO3- and HCO3-/CO3--."""
    T = np.asarray(T, dtype=float)
    lk1 = -356.3094 - 0.06091964 * T + 21834.37 / T + 126.8339 * np.log10(T) - 1684915 / T**2
    lk2 = -107.8871 - 0.03252849 * T + 5151.79 / T + 38.92561 * np.log10(T) - 563713.9 / T**2
    return -lk1, -lk2


def davies(z, I=0.1, A=0.49):
    sI = np.sqrt(I)
    return 10 ** (-A * z**2 * (sI / (1 + sI) - 0.3 * I))


def co2aq(pH, T, dic=0.03, I=0.1):
    """Molality of CO2(aq) in a DIC solution at given pH (activity scale for H+)."""
    pK1, pK2 = carbonate_pK(T)
    g1, g2 = davies(1, I), davies(2, I)
    aH = 10.0 ** (-np.asarray(pH))
    r1 = 10 ** (-pK1) / (aH * g1)            # [HCO3-]/[CO2]
    r2 = r1 * 10 ** (-pK2) * g1 / (aH * g2)  # [CO3--]/[CO2]
    return dic / (1 + r1 + r2)


# Henry constants (mol kg-1 bar-1) at 298.15 K and d ln kH / d(1/T) (K), Sander 2015 ACP compilation.
KH298 = {"CO2": 3.4e-2, "H2": 7.8e-4, "CH4": 1.4e-3}
KH_DT = {"CO2": 2400.0, "H2": 530.0, "CH4": 1600.0}


def kH(sp, T):
    return KH298[sp] * np.exp(KH_DT[sp] * (1 / np.asarray(T) - 1 / 298.15))


def activities(r_h2_co2, r_ch4_co2, pH, T, mapping="M1", dic=0.03, I=0.1):
    a_co2 = co2aq(pH, T, dic, I)  # gamma(neutral) = 1
    if mapping == "M1":
        f_h2 = f_ch4 = 1.0
    elif mapping == "M2":
        f_h2, f_ch4 = kH("H2", T) / kH("CO2", T), kH("CH4", T) / kH("CO2", T)
    else:
        raise ValueError(mapping)
    return a_co2 * r_ch4_co2 * f_ch4, a_co2, a_co2 * r_h2_co2 * f_h2


def dG_from_plume(r_h2_co2, r_ch4_co2, pH, T, mapping="M1", **kw):
    a_ch4, a_co2, a_h2 = activities(r_h2_co2, r_ch4_co2, pH, T, mapping, **kw)
    return dG(T, a_ch4, a_co2, a_h2)
