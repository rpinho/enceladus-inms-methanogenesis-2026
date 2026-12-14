"""Synthetic INMS-like spectra for controls C1-C3 (FREEZE.md)."""
from __future__ import annotations

import numpy as np

from library import Library, design, perturb_library

MAJORS = ["H2", "CH4", "CO2", "NH3"]


def draw_composition(lib: Library, rng, minors_present: bool = True,
                     lo: float = 1e-5, hi: float = 3e-2) -> np.ndarray:
    """Relative densities n_i / n_H2O. Majors log-uniform in published-ish broad ranges;
    minor species log-uniform in [lo, hi] (or zero for the null control)."""
    n = np.zeros(len(lib.species))
    for k, sp in enumerate(lib.species):
        if sp == "H2O":
            n[k] = 1.0
        elif sp in MAJORS:
            n[k] = 10 ** rng.uniform(-3.5, -1.7)
        elif sp in ("CO", "N2"):
            n[k] = 10 ** rng.uniform(-4, -2.5) if minors_present else 10 ** rng.uniform(-4.5, -3)
        else:
            n[k] = 10 ** rng.uniform(np.log10(lo), np.log10(hi)) if minors_present else 0.0
    return n


def simulate(lib: Library, n: np.ndarray, channels: np.ndarray, rng, h2o_peak_counts: float = 1e6,
             bkg_level: float = 5.0, perturb: bool = True, slope_sd: float = 0.1):
    """Return (y, B, truth_lib, s, slope). Generator patterns drawn from the nuisance priors."""
    if perturb:
        tl, s = perturb_library(lib, rng)
        slope = rng.normal(0.0, slope_sd)
    else:
        tl, s, slope = lib, np.ones(len(lib.species)), 0.0
    X = design(tl, channels, slope)
    c = n * s * tl.sigma
    lam_sig = X @ c
    i18 = list(channels).index(18)
    lam_sig *= h2o_peak_counts / lam_sig[i18]
    B = np.full(channels.size, bkg_level, dtype=float)
    y = rng.poisson(B + lam_sig)
    return y, B, tl, s, slope
