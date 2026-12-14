"""Implementation B: Monte-Carlo marginalisation over nuisances + nonnegative Poisson MLE.

For each nuisance draw k (patterns, sensitivities, transmission slope, library choice):
  1. fit c >= 0 by Poisson maximum likelihood on the observed counts,
  2. add statistical scatter by a parametric bootstrap draw (Poisson resample of the fitted
     lambda, refit).
The pooled draws give the marginal distribution of every density ratio.
Detection statistic: LRT = 2 [logL(full) - logL(without j)], nuisances at nominal.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import minimize

from library import Library, densities_from_c, design, perturb_library


def poisson_mle(y: np.ndarray, X: np.ndarray, B: np.ndarray, c0: np.ndarray | None = None,
                maxiter: int = 2000) -> tuple[np.ndarray, float]:
    """Maximise sum y log lam - lam, lam = B + X c, c >= 0. Returns (c, logL)."""
    n = X.shape[1]
    scale = np.maximum(X.sum(axis=0), 1e-30)
    # optimise in u = c*scale (well conditioned: columns of Xs sum to 1), c = u/scale
    Xs = X / scale
    tot = max(y.sum() - B.sum(), 1.0)
    if c0 is None or not np.any(c0 > 0):
        c0 = np.full(n, tot / n) / scale   # u0 = tot/n in u-space (bug fix: was in c-units)

    def f(u):
        lam = B + Xs @ u
        lam = np.maximum(lam, 1e-300)
        val = -(y * np.log(lam) - lam).sum()
        grad = -(Xs.T @ (y / lam - 1.0))
        return val, grad

    u0 = c0 * scale
    res = minimize(f, u0, jac=True, method="L-BFGS-B", bounds=[(0, None)] * n,
                   options={"maxiter": maxiter, "ftol": 1e-14, "gtol": 1e-10})
    # polish with EM (multiplicative) steps, which converge reliably for Poisson NNLS
    u = res.x
    for _ in range(200):
        lam = np.maximum(B + Xs @ u, 1e-300)
        u_new = u * (Xs.T @ (y / lam)) / np.maximum(Xs.sum(axis=0), 1e-30)
        if np.allclose(u_new, u, rtol=1e-9, atol=1e-12):
            u = u_new
            break
        u = u_new
    res2 = minimize(f, u, jac=True, method="L-BFGS-B", bounds=[(0, None)] * n,
                    options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-12})
    u = res2.x if res2.fun <= f(u)[0] else u
    lam = np.maximum(B + Xs @ u, 1e-300)
    logL = float((y * np.log(lam) - lam).sum())
    return u / scale, logL


def lrt(y, X, B, j) -> float:
    c_full, L_full = poisson_mle(y, X, B)
    keep = [k for k in range(X.shape[1]) if k != j]
    _, L_red = poisson_mle(y, X[:, keep], B, c0=c_full[keep])
    return max(0.0, 2.0 * (L_full - L_red))


def fit_marginal(y, channels, B, libs: list[Library], n_draws: int = 200, rng=None,
                 slope_sd: float = 0.1, bootstrap: bool = True, ref: str = "H2O",
                 nuisance_scale: float = 1.0) -> np.ndarray:
    """Return array (n_draws, n_species) of density ratios n_i/n_ref."""
    rng = np.random.default_rng() if rng is None else rng
    out = []
    for k in range(n_draws):
        lib0 = libs[k % len(libs)]
        if nuisance_scale > 0:
            lib, s = perturb_library(lib0, rng, scale=nuisance_scale)
            slope = rng.normal(0.0, slope_sd * nuisance_scale)
        else:
            lib, s, slope = lib0, np.ones(len(lib0.species)), 0.0
        X = design(lib, channels, slope)
        c, _ = poisson_mle(y, X, B)
        if bootstrap:
            lam = B + X @ c
            yb = rng.poisson(lam)
            c, _ = poisson_mle(yb, X, B, c0=c)
        out.append(densities_from_c(c, lib, s, ref=ref))
    return np.array(out)


def fit_fixed(y, channels, B, lib: Library, n_boot: int = 200, rng=None, ref="H2O") -> np.ndarray:
    """Fixed nominal patterns; statistical (bootstrap) scatter only."""
    return fit_marginal(y, channels, B, [lib], n_draws=n_boot, rng=rng, nuisance_scale=0.0,
                        bootstrap=True, ref=ref)
