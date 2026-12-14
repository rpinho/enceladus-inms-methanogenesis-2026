"""Build the frozen fit library from data/ (NIST 70 eV patterns + low-mass fragments + cross sections)."""
from __future__ import annotations

import csv
from functools import lru_cache

import numpy as np

from library import ROOT, build_library, load_patterns, load_xsec

LIB_SPECIES = ["H2O", "H2", "CH4", "CO2", "NH3", "CO", "N2", "HCN", "C2H2", "C2H4", "H2S",
               "CH3OH", "H2CO", "C2H6", "C3H6", "C3H8", "O2", "Ar"]
MINORS = ["HCN", "C2H2", "C2H4", "H2S", "CH3OH", "H2CO", "C2H6", "C3H6", "C3H8", "O2", "Ar"]


def merge_lowmass(pat: dict, path) -> dict:
    """Add m/z entries from data/fragpatterns_lowmass.csv (relative to base peak) where the NIST
    spectrum has none (NIST EI spectra mostly start at m/z 12)."""
    if not path.exists():
        return pat
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            sp = row["species"].strip()
            if sp not in pat:
                continue
            try:
                m = int(round(float(row["mz"])))
                v = float(row["rel_intensity"])
            except ValueError:
                continue
            if pat[sp][m] == 0.0 and np.isfinite(v) and v > 0:
                pat[sp][m] = v
    return pat


@lru_cache(maxsize=4)
def get_library(species: tuple = tuple(LIB_SPECIES), lowmass: bool = True):
    pat = load_patterns(ROOT / "data" / "fragpatterns_nist.csv", list(species))
    if lowmass:
        pat = merge_lowmass(pat, ROOT / "data" / "fragpatterns_lowmass.csv")
    xs = load_xsec(ROOT / "data" / "ionization_xsec.csv") if (ROOT / "data" / "ionization_xsec.csv").exists() else {}
    missing = [s for s in species if s not in xs]
    if missing:
        raise RuntimeError(f"no 70 eV cross section for {missing}; fill data/ionization_xsec.csv")
    return build_library(pat, xs, list(species))
