"""Fit libraries for INMS spectra (FREEZE + A1-A4).

Library.sigma is the TOTAL sensitivity of a species summed over its pattern, so that
expected counts at m are proportional to n_i * sigma_i * P_i(m) with P_i normalised to unit sum.
  - INMS libraries: sigma_i = S_i (sensitivity at the major peak, PDS CAL tables) * sum_k frac_k.
  - NIST library:   sigma_i = BEB 70 eV total ionisation cross section.
"""
from __future__ import annotations

import csv
from functools import lru_cache

import numpy as np

from library import MMAX, ROOT, Library, load_patterns
from libsetup import merge_lowmass

CSN_SPECIES = ["H2O", "H2", "CH4", "CO2", "NH3", "CO", "N2", "HCN", "C2H2", "C2H4", "H2S",
               "CH3OH", "H2CO", "C2H6", "C3H6", "C3H8", "O2", "Ar"]
MINORS = ["HCN", "C2H2", "C2H4", "H2S", "CH3OH", "H2CO", "C2H6", "C3H6", "C3H8", "O2", "Ar"]
MASS = {"H2O": 18.015, "H2": 2.016, "CH4": 16.043, "CO2": 44.01, "NH3": 17.031, "CO": 28.01,
        "N2": 28.014, "HCN": 27.025, "C2H2": 26.038, "C2H4": 28.054, "H2S": 34.08, "CH3OH": 32.042,
        "H2CO": 30.026, "C2H6": 30.07, "C3H6": 42.08, "C3H8": 44.097, "O2": 31.998, "Ar": 39.948,
        "M28": 28.01,
        # C2b contaminants
        "C2H3CN": 53.06, "C2H5CN": 55.08, "C2HCN": 51.05, "C2N2": 52.03, "C4H2": 50.06, "C4H6": 54.09,
        "C6H6": 78.11, "CH2CCH2": 40.06, "CH3CCH": 40.06, "CH3CN": 41.05, "C2H5OH": 46.07,
        "CH3CHO": 44.05, "HCOOH": 46.03}
# CAL_01 open-source 70 eV sensitivities (major peak); H2O has none (A2.4)
OS_SENS = {"H2": 1.82e-4, "CO2": 1.67e-4, "N2": 3.09e-4, "CH4": 3.20e-4}
OS_R_MEDIAN = 0.45     # A2.4
SONG_H2O_M2 = 5.4331e-4  # A4 (relative to m/z 18)


def beb_xsec():
    d = {}
    with open(ROOT / "data/ionization_xsec.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            if "BEB" in r.get("method", "") and r.get("sigma_total_1e-16cm2"):
                d.setdefault(r["species"].strip(), float(r["sigma_total_1e-16cm2"]))
    return d


def cal05():
    pat, sens = {}, {}
    with open(ROOT / "data/fragpatterns_inms_pds.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            sp = r["species"]
            m = int(r["mz"])
            if 1 <= m < MMAX:
                pat.setdefault(sp, np.zeros(MMAX))[m] = float(r["rel_intensity"])
                sens[sp] = float(r["sens"])
    return pat, sens


def _lib(species, pat, sig):
    P = np.array([pat[s] / pat[s].sum() for s in species])
    return Library(list(species), P, np.array([sig[s] for s in species]))


@lru_cache(maxsize=8)
def csn_inms(species=tuple(CSN_SPECIES)):
    pat, sens = cal05()
    nist = merge_lowmass(load_patterns(ROOT / "data/fragpatterns_nist.csv", list(species)),
                         ROOT / "data/fragpatterns_lowmass.csv")
    xs = beb_xsec()
    tot = {s: sens[s] * pat[s].sum() for s in pat}
    common = [s for s in CSN_SPECIES if s in tot and s in xs]  # fixed set: scale independent of request
    k = np.median([tot[s] / xs[s] for s in common])
    P, sig = {}, {}
    for s in species:
        if s in pat:
            P[s], sig[s] = pat[s], tot[s]
        else:
            P[s], sig[s] = nist[s], xs[s] * k
    return _lib(species, P, sig)


@lru_cache(maxsize=8)
def csn_nist(species=tuple(CSN_SPECIES)):
    nist = merge_lowmass(load_patterns(ROOT / "data/fragpatterns_nist.csv", list(species)),
                         ROOT / "data/fragpatterns_lowmass.csv")
    xs = beb_xsec()
    return _lib(species, nist, xs)


@lru_cache(maxsize=4)
def osnb(h2o_m2="song"):
    """OSNB library: H2O, H2, CO2, M28 (lumped m/z 28 term with the N2 OS sensitivity)."""
    pat, sens = cal05()
    h2o = pat["H2O"].copy()
    if h2o_m2 == "song":
        h2o[2] = SONG_H2O_M2
    P = {"H2O": h2o, "H2": pat["H2"], "CO2": pat["CO2"], "M28": np.eye(MMAX)[28]}
    S = {"H2O": sens["H2O"] * OS_R_MEDIAN, "H2": OS_SENS["H2"], "CO2": OS_SENS["CO2"], "M28": OS_SENS["N2"]}
    sig = {s: S[s] * P[s].sum() for s in P}
    return _lib(["H2O", "H2", "CO2", "M28"], P, sig)


def osnb_extra(rng, nominal=False):
    """A2.4 r (H2O OS sensitivity) and A3.4 tau (H2 relative transmission) multipliers."""
    if nominal:
        return {"H2O": 1.0, "H2": 0.5}
    return {"H2O": float(np.exp(rng.normal(0, 0.35))), "H2": float(np.exp(rng.uniform(np.log(0.25), 0.0)))}
