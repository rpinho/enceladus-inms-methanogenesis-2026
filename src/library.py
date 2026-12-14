"""Fragmentation-pattern library and linear forward model for INMS spectra.

Model (FREEZE.md, Method E1):
    lambda(m) = B(m) + T(m) * sum_i c_i * P_i(m)
with c_i = A * n_i * s_i * sigma_i. Ratios n_i/n_j = (c_i/(s_i sigma_i)) / (c_j/(s_j sigma_j)).
"""
from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
MMAX = 100  # channels 1..MMAX-1 used (index = m/z)

# Species whose INMS patterns are better known get tighter priors (FREEZE nuisance 1).
SIG_LN_DEFAULT = 0.25
SIG_LN_TIGHT = {"H2O": 0.15, "CO2": 0.15}
SIG_LN_H2O_M2 = 0.5  # H2O -> H2+ (m/z 2) ratio
SIG_LN_SENS = 0.2


@dataclass
class Library:
    species: list[str]
    P: np.ndarray            # (n_species, MMAX) normalised to sum 1
    sigma: np.ndarray        # (n_species,) ionisation cross sections (relative units)
    source: dict = field(default_factory=dict)

    def index(self, name: str) -> int:
        return self.species.index(name)

    def subset(self, names):
        idx = [self.index(n) for n in names]
        return Library([self.species[i] for i in idx], self.P[idx].copy(), self.sigma[idx].copy(),
                       {n: self.source.get(n) for n in names})


def load_patterns(path: Path, species: list[str] | None = None, min_rel: float = 0.0) -> dict:
    """Read species,mz,rel_intensity CSV -> {species: array(MMAX)} normalised to base peak 1."""
    out: dict[str, np.ndarray] = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            sp = row["species"].strip()
            if species is not None and sp not in species:
                continue
            m = int(round(float(row["mz"])))
            if not (1 <= m < MMAX):
                continue
            v = float(row["rel_intensity"])
            out.setdefault(sp, np.zeros(MMAX))[m] = max(out.get(sp, np.zeros(MMAX))[m], v)
    for sp, p in out.items():
        p[p < min_rel * p.max()] = 0.0
        out[sp] = p / p.max()
    return out


def load_xsec(path: Path) -> dict:
    d = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            try:
                d[row["species"].strip()] = float(row["sigma_70eV_A2"])
            except (KeyError, ValueError):
                continue
    return d


def build_library(patterns: dict, xsec: dict, species: list[str]) -> Library:
    P = np.array([patterns[s] / patterns[s].sum() for s in species])
    sig = np.array([xsec[s] for s in species])
    return Library(list(species), P, sig)


def perturb_library(lib: Library, rng: np.random.Generator, scale: float = 1.0) -> tuple[Library, np.ndarray]:
    """Draw one realisation of pattern + sensitivity nuisances (FREEZE nuisances 1 and 3).

    Each non-base peak of each species gets a log-normal multiplier; the pattern is renormalised.
    Returns (perturbed library, sensitivity multipliers s_i)."""
    P = lib.P.copy()
    for k, sp in enumerate(lib.species):
        p = P[k]
        base = int(np.argmax(p))
        sig = SIG_LN_TIGHT.get(sp, SIG_LN_DEFAULT) * scale
        nz = np.nonzero(p)[0]
        mult = np.exp(rng.normal(0.0, sig, size=nz.size))
        if sp == "H2O" and 2 in nz:
            mult[list(nz).index(2)] = np.exp(rng.normal(0.0, SIG_LN_H2O_M2 * scale))
        mult[list(nz).index(base)] = 1.0
        p = p.copy()
        p[nz] *= mult
        P[k] = p / p.sum()
    s = np.exp(rng.normal(0.0, SIG_LN_SENS * scale, size=len(lib.species)))
    return Library(lib.species, P, lib.sigma.copy(), lib.source), s


def design(lib: Library, channels: np.ndarray, transmission_slope: float = 0.0) -> np.ndarray:
    """Design matrix X (n_channels, n_species): X[m,i] = T(m) P_i(m)."""
    T = np.exp(transmission_slope * np.log(channels / 18.0))
    return lib.P[:, channels].T * T[:, None]


def densities_from_c(c: np.ndarray, lib: Library, s: np.ndarray | None = None, ref: str = "H2O") -> np.ndarray:
    s = np.ones(len(lib.species)) if s is None else s
    n = c / (s * lib.sigma)
    return n / n[lib.index(ref)]
