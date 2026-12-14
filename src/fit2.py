"""Implementation B on real spectrum rows (exposure, counters, ram factor, OSNB nuisances).

fit_spectrum() returns draws of density ratios n_i/n_H2O marginalised over nuisances
(FREEZE nuisances 1, 3, 5; A2.3 ram factor; A2.4 r; A3.4 tau) plus a parametric bootstrap.
"""
from __future__ import annotations

import numpy as np

from fit_mc import poisson_mle
from inmslib import MASS
from library import Library, perturb_library
from spectra import Spectrum, ram_coefficient


def design_rows(lib: Library, spec: Spectrum, slope=0.0):
    T = np.exp(slope * np.log(spec.ch / 18.0))
    return lib.P[:, spec.ch].T * (T * spec.expo)[:, None]


def ram_factors(lib, spec, source):
    if source != "csn":
        return np.ones(len(lib.species))
    F = np.array([ram_coefficient(spec.speed, spec.ram_angle, MASS[s]) for s in lib.species])
    return F / F[lib.index("H2O")]


def ratios(c, lib, s, F):
    n = c / (s * lib.sigma * F)
    return n / n[lib.index("H2O")]


GAIN_ARCHIVE = 4459.6
GAIN_RANGE = (4460.0, 5700.0)   # A6
USE_GAIN_NUISANCE = True


def one_draw(spec, lib0, source, rng, nominal=False, extra=None, bootstrap=True, slope_sd=0.1,
             drop=None, return_c=False):
    if nominal:
        lib, s, slope = lib0, np.ones(len(lib0.species)), 0.0
    else:
        lib, s = perturb_library(lib0, rng)
        slope = rng.normal(0.0, slope_sd)
    if extra is not None:
        for sp, v in extra(rng, nominal).items():
            s[lib.index(sp)] *= v
    X = design_rows(lib, spec, slope)
    B = spec.B
    c2rows = spec.counter == 2
    if USE_GAIN_NUISANCE and not nominal and np.any(c2rows):   # A6: rescale counter-2 rows by 4459.6/G
        f = GAIN_ARCHIVE / rng.uniform(*GAIN_RANGE)
        X = X.copy(); X[c2rows] *= f
        B = B.copy(); B[c2rows] *= f
    keep = np.arange(len(lib.species)) if drop is None else np.array([k for k in range(len(lib.species)) if k not in drop])
    c = np.zeros(len(lib.species))
    c[keep], L = poisson_mle(spec.y, X[:, keep], B)
    if bootstrap:
        yb = rng.poisson(B + X @ c)
        c[keep], _ = poisson_mle(yb, X[:, keep], B, c0=c[keep])
    F = ram_factors(lib, spec, source)
    r = ratios(c, lib, s, F)
    return (r, c, L) if return_c else r


def fit_spectrum(spec, libs, source, n_draws=200, rng=None, extra=None, nominal=False, bootstrap=True):
    rng = np.random.default_rng() if rng is None else rng
    return np.array([one_draw(spec, libs[k % len(libs)], source, rng, nominal=nominal, extra=extra,
                              bootstrap=bootstrap) for k in range(n_draws)])


def lrt_rows(spec, lib, j):
    X = design_rows(lib, spec)
    c, Lf = poisson_mle(spec.y, X, spec.B)
    keep = [k for k in range(X.shape[1]) if k != j]
    _, Lr = poisson_mle(spec.y, X[:, keep], spec.B, c0=c[keep])
    return max(0.0, 2 * (Lf - Lr))


def simulate_rows(spec, lib0, source, n_true, rng, extra=None, perturb=True):
    """Synthetic counts on the real row structure; amplitude matched to the observed m/z 18 counts (A2.8)."""
    if perturb:
        lib, s = perturb_library(lib0, rng)
        slope = rng.normal(0.0, 0.1)
    else:
        lib, s, slope = lib0, np.ones(len(lib0.species)), 0.0
    if extra is not None:
        for sp, v in extra(rng, not perturb).items():
            s[lib.index(sp)] *= v
    F = ram_factors(lib, spec, source)
    X = design_rows(lib, spec, slope)
    sig = X @ (n_true * s * lib.sigma * F)
    i18 = (spec.ch == 18) & (spec.counter == 1)
    if not np.any(i18):
        i18 = spec.ch == 18
    sig *= spec.y[i18].sum() / max(sig[i18].sum(), 1e-30)
    y = rng.poisson(spec.B + sig).astype(float)
    return Spectrum(spec.name + "-synth", spec.ch, spec.counter, y, spec.expo, spec.B, spec.n_ip,
                    spec.window_s, spec.speed, spec.ram_angle)
