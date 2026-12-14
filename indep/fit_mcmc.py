"""Independent Bayesian fitter for Cassini INMS neutral mass spectra (implementation B).

Written from FREEZE.md "Method (E1)" only; it shares no code with src/.

Forward model at integer m/z channel m:
    lambda(m) = B(m) + T(m) * sum_i c_i P_i(m),   T(m) = exp(slope * ln(m/18)),
    c_i = A * n_i * sigma_i * s_i,                n_H2O = 1.
Optional H2 wall term: n_H2,eff = n_H2 + k_wall * n_H2O.
Poisson likelihood; sampled with emcee (vectorised log-probability).

Sampled parameter vector (in this order):
    log10 n_i        for every library species except H2O   prior U(-7, 0)
    log10 A          overall amplitude                       prior flat (wide box)
    slope            transmission slope                      prior N(0, 0.1)
    u_s[i]           sensitivity, ln s_i = 0.2 u_s[i]        prior N(0, 1)   (every species)
    u_p[k]           pattern nuisance, ln mult = sig_k u_p[k] prior N(0, 1)
                     (every non-base peak with rel >= 0.01 of base; sig 0.25,
                      0.15 for H2O and CO2, 0.5 for H2O m/z 2); patterns renormalised
                      to unit sum after perturbation
    log10 k_wall     only if wall=True                        prior U(-4, -1)
"""
from __future__ import annotations

import os
import time
import warnings

import numpy as np
import pandas as pd
from scipy.optimize import minimize

LN10 = np.log(10.0)
LOGN_LO, LOGN_HI = -7.0, 0.0
LOGA_LO, LOGA_HI = -10.0, 25.0
LOGK_LO, LOGK_HI = -4.0, -1.0
SLOPE_SD = 0.1
SENS_SD = 0.2

# ---------------------------------------------------------------------------
# FALLBACK 70 eV total electron-impact ionisation cross sections, Angstrom^2.
# Used ONLY when data/ionization_xsec.csv is absent or lacks a species.
# Values are approximate literature values recalled for this fallback and were NOT
# re-checked against the sources in this session; the per-species sensitivity
# nuisance (sigma_ln 0.2) is meant to cover errors of this size.  Overall scale is
# absorbed by the amplitude A, so only ratios matter.
# ---------------------------------------------------------------------------
FALLBACK_XSEC_A2 = {
    # species: (sigma_70eV [A^2], source)
    "H2O": (2.2, "Itikawa & Mason 2005, J. Phys. Chem. Ref. Data 34, 1 (recommended total)"),
    "H2": (0.96, "Yoon et al. 2008, J. Phys. Chem. Ref. Data 37, 913 (recommended total)"),
    "CH4": (3.5, "Song et al. 2015, J. Phys. Chem. Ref. Data 44, 023101 (recommended total)"),
    "CO2": (3.3, "Itikawa 2002, J. Phys. Chem. Ref. Data 31, 749 (Straub et al. 1996 data)"),
    "NH3": (3.0, "Rejoub, Lindsay & Stebbings 2001, J. Chem. Phys. 115, 5053"),
    "CO": (2.5, "Itikawa 2015, J. Phys. Chem. Ref. Data 44, 013105"),
    "N2": (2.5, "Itikawa 2006, J. Phys. Chem. Ref. Data 35, 31"),
    "O2": (2.4, "Itikawa 2009, J. Phys. Chem. Ref. Data 38, 1 (Straub et al. 1996 data)"),
    "Ar": (2.6, "Rapp & Englander-Golden 1965, J. Chem. Phys. 43, 1464"),
    "HCN": (3.6, "NIST Electron-Impact Cross Section Database (BEB, Kim et al.)"),
    "C2H2": (4.4, "Tian & Vidal 1998, J. Phys. B 31, 895"),
    "C2H4": (5.1, "Tian & Vidal 1998, J. Phys. B 31, 895"),
    "C2H6": (6.4, "Tian & Vidal 1998, J. Phys. B 31, 895"),
    "H2S": (4.3, "Lindsay, Rejoub & Stebbings 2003, J. Chem. Phys. 118, 5894"),
    "CH3OH": (4.6, "Rejoub, Morton, Lindsay & Stebbings 2003, J. Chem. Phys. 118, 1756"),
    "H2CO": (3.9, "NIST Electron-Impact Cross Section Database (BEB, Kim et al.)"),
    "C3H6": (8.0, "NIST Electron-Impact Cross Section Database (BEB, Kim et al.)"),
    "C3H8": (8.6, "Nishimura & Tawara 1994, J. Phys. B 27, 2063"),
    "CH3CN": (5.7, "NIST Electron-Impact Cross Section Database (BEB, Kim et al.)"),
    "HCOOH": (5.0, "NIST Electron-Impact Cross Section Database (BEB, Kim et al.)"),
    "C2H5OH": (7.4, "Rejoub et al. 2003, J. Chem. Phys. 118, 1756"),
    "CH3CHO": (6.4, "NIST Electron-Impact Cross Section Database (BEB, Kim et al.)"),
    "PH3": (4.8, "NIST Electron-Impact Cross Section Database (BEB, Kim et al.)"),
}


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------
def load_patterns(patterns_csv, species):
    """Return {species: (mz int array, rel array normalised to base = 1)}."""
    df = pd.read_csv(patterns_csv)
    df = df[pd.to_numeric(df["mz"], errors="coerce").notna()]
    out = {}
    for sp in species:
        d = df[df["species"] == sp]
        if d.empty:
            raise KeyError(f"no fragmentation pattern for {sp} in {patterns_csv}")
        g = d.groupby(d["mz"].astype(float).round().astype(int))["rel_intensity"].sum()
        mz = g.index.to_numpy(int)
        rel = g.to_numpy(float)
        keep = rel > 0
        mz, rel = mz[keep], rel[keep]
        out[sp] = (mz, rel / rel.max())
    return out


def load_xsec(xsec_csv, species):
    """Return (sigma array in A^2, list of source strings)."""
    table = {}
    if xsec_csv is not None:
        try:
            df = pd.read_csv(xsec_csv)
        except FileNotFoundError:
            df = None
        if df is not None:
            spcol = [c for c in df.columns if c.lower() in ("species", "molecule", "name")][0]
            ecol = [c for c in df.columns if c.lower().startswith("energy")]
            if ecol:
                df = df[np.isclose(pd.to_numeric(df[ecol[0]], errors="coerce"), 70.0)]
            cands = [c for c in df.columns
                     if any(k in c.lower() for k in ("sigma", "xsec", "cross"))
                     and pd.api.types.is_numeric_dtype(df[c])]
            if cands:
                col = cands[0]
                cl = col.lower().replace(" ", "")
                # duplicate species rows: prefer a row whose method says "experiment",
                # otherwise the first listed row (the file's NIST BEB block)
                if "method" in df.columns:
                    df = df.assign(_pref=~df["method"].astype(str).str.contains("experiment", case=False))
                    df = df.reset_index(drop=True).reset_index().sort_values(["_pref", "index"])
                    df = df[pd.to_numeric(df[col], errors="coerce") > 0]
                    df = df.drop_duplicates(spcol, keep="first")
                for _, r in df.iterrows():
                    v = float(r[col])
                    if not np.isfinite(v) or v <= 0:
                        continue
                    # units: "1e-16cm2" or "A2"/"angstrom" -> already A^2; bare cm^2 -> x1e16
                    if "1e-16" in cl or "e-16" in cl or "a2" in cl or "angstrom" in cl:
                        pass
                    elif "cm" in cl or v < 1e-10:
                        v *= 1e16
                    if not (0.05 < v < 100):
                        raise ValueError(f"cross section {r[spcol]}={v} A^2 implausible; check units of {col}")
                    table[str(r[spcol])] = (v, f"{os.path.basename(str(xsec_csv))}:{col}")
    sig, src = [], []
    for sp in species:
        if sp in table:
            v, s = table[sp]
        elif sp in FALLBACK_XSEC_A2:
            v, s = FALLBACK_XSEC_A2[sp]
            s = "FALLBACK: " + s
        else:
            raise KeyError(f"no ionisation cross section for {sp}")
        sig.append(v)
        src.append(s)
    return np.array(sig), src


def load_sens(sens_csv, species):
    """INMS calibration sensitivities: sigma_i = sens_i * sum(rel_intensity of species i in
    that file).  Returns (sigma array, sources).  Patterns must come from the same file."""
    df = pd.read_csv(sens_csv)
    sig, src = [], []
    for sp in species:
        d = df[df["species"] == sp]
        if d.empty or not np.isfinite(pd.to_numeric(d["sens"], errors="coerce")).any():
            raise KeyError(f"no INMS sensitivity for {sp} in {sens_csv}")
        sens = float(pd.to_numeric(d["sens"], errors="coerce").dropna().iloc[0])
        sig.append(sens * float(d["rel_intensity"].sum()))
        src.append(f"{os.path.basename(str(sens_csv))}: sens*sum(rel)")
    return np.array(sig), src


def peak_sigma(sp, mz):
    if sp == "H2O" and mz == 2:
        return 0.5
    if sp in ("H2O", "CO2"):
        return 0.15
    return 0.25


# ---------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------
class Model:
    def __init__(self, channels, B, species, patterns, sigma, wall=False,
                 vary_patterns=True, vary_sens=True, vary_slope=True, expo=None, F=None):
        """channels: integer m/z per data row (rows may repeat a channel, e.g. one per
        detector counter).  expo: per-row exposure multiplying the signal (default 1).
        sigma: per-species total sensitivity (cross section or INMS sens*sum(pattern)).
        F: optional per-species density divisor ("ram factor"); c_i = A n_i sigma_i s_i F_i.
        """
        species = list(species)
        if "H2O" not in species:
            raise ValueError("H2O must be in the library (reference species)")
        if wall and "H2" not in species:
            raise ValueError("wall=True requires H2 in the library")
        # put H2O first
        species = ["H2O"] + [s for s in species if s != "H2O"]
        self.species = species
        self.K = K = len(species)
        self.ch = np.asarray(channels, int)
        self.B = np.broadcast_to(np.asarray(B, float), self.ch.shape).copy()
        idx = {s: i for i, s in enumerate(species)}
        self.sigma = np.array([sigma[s] for s in species]) if isinstance(sigma, dict) else np.asarray(sigma)
        self.F = np.array([(F or {}).get(s, 1.0) for s in species], float)
        self.sigma_eff = self.sigma * self.F
        self.expo = (np.ones(len(self.ch)) if expo is None
                     else np.broadcast_to(np.asarray(expo, float), self.ch.shape).copy())

        p_sp, p_rel, p_ch, self.pert, self.pert_sig, self.pert_label = [], [], [], [], [], []
        for s in species:
            mz, rel = patterns[s]
            base = int(np.argmax(rel))
            for j, (m, r) in enumerate(zip(mz, rel)):
                p_sp.append(idx[s]); p_rel.append(r); p_ch.append(int(m))
                # FREEZE: every secondary peak >= 1 % of base; the H2O -> m/z 2 (H2+) ratio
                # is named explicitly (sigma 0.5), so it is perturbed even below 1 %.
                if j != base and (r >= 0.01 or (s == "H2O" and int(m) == 2)):
                    self.pert.append(len(p_rel) - 1)
                    self.pert_sig.append(peak_sigma(s, int(m)))
                    self.pert_label.append(f"{s}:{int(m)}")
        self.p_sp = np.array(p_sp); self.p_rel = np.array(p_rel); p_ch = np.array(p_ch)
        self.pert = np.array(self.pert, int); self.pert_sig = np.array(self.pert_sig)
        self.NP = len(self.p_rel)
        self.S = np.zeros((self.NP, K)); self.S[np.arange(self.NP), self.p_sp] = 1.0
        # peak -> data rows; a peak seen by several rows feeds each of them; peaks whose
        # m/z has no row are lost (still counted in the pattern normalisation)
        self.M = (p_ch[:, None] == self.ch[None, :]).astype(float)
        self.logm18 = np.log(self.ch / 18.0)
        self.h2 = idx.get("H2", None)

        self.wall = wall
        self.vary_patterns, self.vary_sens, self.vary_slope = vary_patterns, vary_sens, vary_slope
        # parameter layout
        names = [f"log10_{s}" for s in species[1:]] + ["log10_A"]
        if vary_slope:
            names.append("slope")
        if vary_sens:
            names += [f"u_sens_{s}" for s in species]
        if vary_patterns:
            names += [f"u_pat_{l}" for l in self.pert_label]
        if wall:
            names.append("log10_kwall")
        self.names = names
        self.ndim = len(names)
        lo = np.full(self.ndim, -np.inf); hi = np.full(self.ndim, np.inf)
        lo[:K - 1], hi[:K - 1] = LOGN_LO, LOGN_HI
        lo[K - 1], hi[K - 1] = LOGA_LO, LOGA_HI
        if wall:
            lo[-1], hi[-1] = LOGK_LO, LOGK_HI
        self.lo, self.hi = lo, hi

    def set_amplitude_box(self, centre, half_width=10.0):
        """Flat prior on log10 A, centred on a data-based estimate (A is a pure scale)."""
        self.lo[self.K - 1] = centre - half_width
        self.hi[self.K - 1] = centre + half_width

    # -- unpack ------------------------------------------------------------
    def _split(self, th):
        K = self.K
        i = K
        logn = th[:, :K - 1]
        logA = th[:, K - 1]
        slope = np.zeros(len(th)); us = np.zeros((len(th), K)); up = np.zeros((len(th), len(self.pert)))
        if self.vary_slope:
            slope = th[:, i]; i += 1
        if self.vary_sens:
            us = th[:, i:i + K]; i += K
        if self.vary_patterns:
            up = th[:, i:i + len(self.pert)]; i += len(self.pert)
        logk = th[:, i] if self.wall else None
        return logn, logA, slope, us, up, logk

    def expected(self, th):
        th = np.atleast_2d(th)
        logn, logA, slope, us, up, logk = self._split(th)
        W = len(th)
        n = np.concatenate([np.ones((W, 1)), 10.0 ** logn], axis=1)
        if self.wall:
            n[:, self.h2] = n[:, self.h2] + 10.0 ** logk
        c = (10.0 ** logA)[:, None] * n * self.sigma_eff[None, :] * np.exp(SENS_SD * us)
        vals = np.broadcast_to(self.p_rel, (W, self.NP)).copy()
        if len(self.pert):
            vals[:, self.pert] *= np.exp(self.pert_sig[None, :] * up)
        sums = vals @ self.S                                   # (W, K)
        w = vals * (c / sums)[:, self.p_sp]                    # (W, NP)
        sig = w @ self.M                                       # (W, C)
        T = np.exp(slope[:, None] * self.logm18[None, :])
        return self.B[None, :] + self.expo[None, :] * T * sig

    def log_prior(self, th):
        th = np.atleast_2d(th)
        inb = np.all((th >= self.lo) & (th <= self.hi), axis=1)
        lp = np.zeros(len(th))
        _, _, slope, us, up, _ = self._split(th)
        lp += -0.5 * (slope / SLOPE_SD) ** 2 * self.vary_slope
        lp += -0.5 * np.sum(us ** 2, axis=1) - 0.5 * np.sum(up ** 2, axis=1)
        return np.where(inb, lp, -np.inf)

    def log_like(self, th, y):
        # Poisson log-likelihood minus its saturated value (a constant), i.e. -deviance/2;
        # keeps numbers O(n_channels) for the optimiser.
        lam = self.expected(th)
        ysat = np.where(y > 0, y * np.log(np.where(y > 0, y, 1.0)), 0.0) - y
        return np.sum(y[None, :] * np.log(lam) - lam - ysat[None, :], axis=1)

    def log_prob(self, th, y, box=True):
        """Log posterior. box=False drops the hard prior bounds (smooth extension used
        only by the optimiser's finite differences; the sampler always uses box=True)."""
        th = np.atleast_2d(th)
        lp = self.log_prior(th)
        if not box:
            _, _, slope, us, up, _ = self._split(th)
            lp = (-0.5 * (slope / SLOPE_SD) ** 2 * self.vary_slope
                  - 0.5 * np.sum(us ** 2, axis=1) - 0.5 * np.sum(up ** 2, axis=1))
        out = np.full(len(th), -np.inf)
        ok = np.isfinite(lp)
        if ok.any():
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                ll = self.log_like(th[ok], y)
            out[ok] = np.where(np.isfinite(ll), lp[ok] + ll, -np.inf)
        return out


# ---------------------------------------------------------------------------
# Optimisation helpers (batched finite differences)
# ---------------------------------------------------------------------------
def _fd_grad(f, x, h=1e-5):
    d = len(x)
    X = np.repeat(x[None, :], 2 * d, axis=0)
    X[np.arange(d), np.arange(d)] += h
    X[d + np.arange(d), np.arange(d)] -= h
    v = f(X)
    return (v[:d] - v[d:]) / (2 * h)


def _fd_hess(f, x, h=1e-4):
    d = len(x)
    H = np.zeros((d, d))
    f0 = f(x[None, :])[0]
    E = np.eye(d) * h
    # diagonal
    fp = f(x + E); fm = f(x - E)
    H[np.diag_indices(d)] = (fp - 2 * f0 + fm) / h ** 2
    iu = np.triu_indices(d, 1)
    for start in range(0, len(iu[0]), 600):
        a = iu[0][start:start + 600]; b = iu[1][start:start + 600]
        X = np.repeat(x[None, :], 4 * len(a), axis=0)
        n = len(a); r = np.arange(n)
        X[r, a] += h; X[r, b] += h
        X[n + r, a] += h; X[n + r, b] -= h
        X[2 * n + r, a] -= h; X[2 * n + r, b] += h
        X[3 * n + r, a] -= h; X[3 * n + r, b] -= h
        v = f(X)
        H[a, b] = H[b, a] = (v[:n] - v[n:2 * n] - v[2 * n:3 * n] + v[3 * n:]) / (4 * h * h)
    return H


def _em_poisson(y, B, Fm, n_iter=5000, tol=1e-10):
    """Poisson MLE of c >= 0 in y ~ Poisson(B + Fm @ c) (multiplicative EM updates)."""
    c = np.full(Fm.shape[1], max(y.sum() - B.sum(), 1.0) / max(Fm.sum(), 1e-300))
    colsum = Fm.sum(axis=0)
    for _ in range(n_iter):
        lam = B + Fm @ c
        cn = c * (Fm.T @ (y / lam)) / colsum
        if np.max(np.abs(cn - c) / (c + 1e-300 + 1e-12 * c.max())) < tol:
            c = cn
            break
        c = cn
    return c


def _lm_maximise(f, x0, lo, hi, mask=None, n_iter=60, h=1e-4):
    """Damped Newton (Levenberg-Marquardt) maximisation of f with box clipping.

    Uses batched finite-difference gradient and Hessian; only accepts steps that
    increase f.  Robust to the very different curvature scales of this problem
    (L-BFGS-B's first Cauchy step jumps to the box bounds here).
    """
    x = np.asarray(x0, float).copy()
    mask = np.ones(len(x), bool) if mask is None else mask
    eps = 1e-9

    def full(z):
        X = np.repeat(x[None, :], len(z), axis=0)
        X[:, mask] = z
        return f(X)

    z = x[mask]
    l, u = lo[mask] + eps, hi[mask] - eps
    z = np.clip(z, l, u)
    fz = full(z[None, :])[0]
    mu = 1e-3
    n_ok = 0
    for it in range(n_iter):
        g = _fd_grad(full, z)
        Hm = -_fd_hess(full, z, h=h)
        Hm = 0.5 * (Hm + Hm.T)
        # coordinates pinned at a bound with gradient pushing outward are frozen
        free = ~(((z <= l + 1e-7) & (g < 0)) | ((z >= u - 1e-7) & (g > 0)))
        improved = False
        for _ in range(30):
            A = Hm[np.ix_(free, free)].copy()
            dg = np.abs(np.diag(A))
            A[np.diag_indices_from(A)] += mu * (dg + 1.0)
            try:
                step = np.linalg.solve(A, g[free])
            except np.linalg.LinAlgError:
                mu *= 10
                continue
            zn = z.copy()
            zn[free] = np.clip(z[free] + step, l[free], u[free])
            fn = full(zn[None, :])[0]
            if np.isfinite(fn) and fn > fz:
                improved = True
                break
            mu *= 10
        if not improved:
            break
        dz = np.max(np.abs(zn - z))
        df = fn - fz
        z, fz = zn, fn
        mu = max(mu / 10, 1e-9)
        n_ok += 1
        if df < 1e-6 and dz < 1e-6:
            break
    x[mask] = z
    return x, dict(success=True, nit=n_ok, f=fz)


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------
def fit(y, channels, B, species, patterns_csv, xsec_csv=None, wall=False, **kw):
    """Fit one spectrum given one value per integer m/z channel.  See fit_rows for the
    keyword options and the returned dict (this is fit_rows with expo = 1)."""
    return fit_rows(channels, y, B, None, species, patterns_csv, xsec_csv=xsec_csv,
                    wall=wall, **kw)


def fit_rows(ch, y, B, expo, species, patterns_csv=None, xsec_csv=None, sens_csv=None,
             F=None, wall=False, nsteps=12000, nwalkers=None, burn_frac=0.4, seed=0,
             thin=25, vary_patterns=True, vary_sens=True, vary_slope=True, progress=False,
             moves=None, init_inflate=1.5, sens_mode="analytic", init_pattern_prior=False):
    """Fit one spectrum given as rows.

    ch, y, B, expo : per-row integer m/z, summed counts, expected background counts and
                     exposure; lambda_row = B + expo * T(ch) * sum_i c_i P_i(ch).  A channel
                     may appear in several rows (e.g. one per detector counter).
    species        : library (must include H2O).
    xsec_csv       : 70 eV cross sections (sigma_i), with labelled fallback values.
    sens_csv       : instead of xsec_csv, INMS sensitivities (columns species, mz,
                     rel_intensity, sens): sigma_i = sens_i * sum(rel_intensity) and the
                     patterns are taken from this same file (patterns_csv is then ignored).
    F              : optional {species: density divisor} ("ram factor"):
                     c_i = A n_i sigma_i s_i F_i, so n_i/n_H2O = (c_i/(sigma_i s_i F_i)) /
                     (c_H2O/(sigma_H2O s_H2O F_H2O)).
    Returns keys: 'samples' {species: log10 n/n_H2O}, 'derived' {CH4/H2, CO2/H2, CH4/CO2:
    log10 ratios}, 'kwall' (if wall), 'summary' (median, 68 %, 95 % intervals), 'mle',
    'map', 'diagnostics' (acceptance, tau per parameter, steps/tau, runtime, xsec sources).

    sens_mode='analytic' (default): the likelihood depends on the sensitivities only through
    m_i = log10 n_i + e_i - e_H2O (e = log10 s) and A*s_H2O, an exact degeneracy.  The
    sampler therefore runs on m_i (box prior [-7, 0] applied to m_i) and e ~ N(0, 0.2/ln10)
    is drawn from its prior afterwards: log10 n_i = m_i - e_i + e_H2O.  Exact except that
    the hard [1e-7, 1] box acts on m_i instead of n_i (matters only within ~0.3 dex of
    the box edges).  sens_mode='sampled' samples u_sens directly with emcee (mixes badly
    along the exact ridges; kept for comparison).
    """
    import emcee

    t0 = time.time()
    rng = np.random.default_rng(seed)
    y = np.asarray(y, float)
    if sens_csv is not None:
        pats = load_patterns(sens_csv, species)
        sig, src = load_sens(sens_csv, species)
    else:
        pats = load_patterns(patterns_csv, species)
        sig, src = load_xsec(xsec_csv, species)
    analytic_sens = vary_sens and sens_mode == "analytic"
    model = Model(ch, B, species, pats, dict(zip(species, sig)), wall=wall,
                  vary_patterns=vary_patterns, vary_sens=vary_sens and not analytic_sens,
                  vary_slope=vary_slope, expo=expo, F=F)
    K = model.K
    f = lambda X: model.log_prob(X, y)

    # --- initial point: nuisances nominal, H2O amplitude from the data ------------
    x0 = np.zeros(model.ndim)
    x0[:K - 1] = -4.0
    j18 = np.where(model.ch == 18)[0]
    lam1 = model.expected(x0)[0] - model.B          # signal for A = 1
    if len(j18):
        a = max((y[j18] - model.B[j18]).sum(), 1.0) / max(lam1[j18].sum(), 1e-300)
    else:
        a = max(y.sum() - model.B.sum(), 1.0) / lam1.sum()
    x0[K - 1] = np.log10(a)
    model.set_amplitude_box(x0[K - 1])
    if wall:
        x0[-1] = -2.5
    # Poisson MLE over abundances + amplitude, nuisances at nominal.  At nominal
    # nuisances the model is linear in c_i, so the MLE is a non-negative Poisson
    # regression solved exactly by EM; then mapped to (log10 n_i, log10 A).
    Fm = np.empty((len(model.ch), K))
    for i in range(K):
        e = np.zeros(model.ndim)
        e[:K - 1] = -60.0            # all other species effectively zero
        if i > 0:
            e[i - 1] = 0.0
        e[K - 1] = 0.0
        if wall:
            e[-1] = -60.0
        Fm[:, i] = (model.expected(e)[0] - model.B)
    c = _em_poisson(y, model.B, Fm)
    x_mle = x0.copy()
    x_mle[K - 1] = np.log10(max(c[0], 1e-300))
    x_mle[:K - 1] = np.clip(np.log10(np.maximum(c[1:], 1e-300) / max(c[0], 1e-300)),
                            LOGN_LO + 1e-3, LOGN_HI - 1e-3)
    if wall:   # split the H2 signal between plume H2 and the wall term
        x_mle[-1] = np.clip(x_mle[model.h2 - 1] - 0.3, LOGK_LO + 1e-3, LOGK_HI - 1e-3)
        x_mle[model.h2 - 1] = np.clip(x_mle[model.h2 - 1] - 0.3, LOGN_LO + 1e-3, LOGN_HI - 1e-3)
    # polish the fixed-nuisance MLE (EM converges slowly on ill-conditioned directions)
    f_smooth = lambda X: model.log_prob(X, y, box=False)
    mmask = np.zeros(model.ndim, bool); mmask[:K] = True
    if wall:
        mmask[-1] = True
    x_mle, r1 = _lm_maximise(f_smooth, x_mle, model.lo, model.hi, mmask)
    # MAP over everything (damped Newton)
    x_map, r2 = _lm_maximise(f_smooth, x_mle, model.lo, model.hi)

    # --- Laplace covariance for walker initialisation --------------------------
    H = -_fd_hess(f_smooth, x_map)
    H = 0.5 * (H + H.T)
    reg = np.zeros(model.ndim)
    reg[:K - 1] = 1.0 / 1.0 ** 2               # at most ~1 dex initial spread
    if wall:
        reg[-1] = 1.0
    H = H + np.diag(reg) + 1e-8 * np.eye(model.ndim)
    try:
        w, V = np.linalg.eigh(H)
        w = np.clip(w, 1e-6, None)
        L = V / np.sqrt(w)
    except np.linalg.LinAlgError:
        L = np.eye(model.ndim) * 0.01
    nw = nwalkers or max(2 * model.ndim + 2, 64)
    nw += nw % 2
    p0 = x_map[None, :] + init_inflate * (rng.standard_normal((nw, model.ndim)) @ L.T)
    if init_pattern_prior and model.vary_patterns and len(model.pert):
        # start pattern nuisances from their N(0,1) prior (over-dispersed); Laplace is
        # blind to the funnel (multiplier free when the species is absent)
        i0 = K + int(model.vary_slope) + K * int(model.vary_sens)
        p0[:, i0:i0 + len(model.pert)] = rng.standard_normal((nw, len(model.pert)))
    # reflect into bounds
    for _ in range(5):
        p0 = np.where(p0 < model.lo, 2 * model.lo - p0, p0)
        p0 = np.where(p0 > model.hi, 2 * model.hi - p0, p0)
    p0 = np.clip(p0, model.lo + 1e-9, model.hi - 1e-9)
    bad = ~np.isfinite(f(p0))
    n_bad_init = int(bad.sum())
    while bad.any():   # replace failures by a tight ball around the MAP
        p0[bad] = x_map + 1e-3 * rng.standard_normal((bad.sum(), model.ndim)) @ L.T
        p0 = np.clip(p0, model.lo + 1e-9, model.hi - 1e-9)
        bad = ~np.isfinite(f(p0))

    if moves is None:
        # DEMove only.  A 0.8 DEMove + 0.2 DESnookerMove mixture (emcee 3.1.6) samples a
        # 76-d standard normal with sd 0.82 instead of 1.00 (see README), i.e. the snooker
        # move is biased here; DEMove alone and StretchMove give 1.00.  DEMove has the
        # shorter autocorrelation time on this problem.
        moves = emcee.moves.DEMove()
    sampler = emcee.EnsembleSampler(nw, model.ndim, f, vectorize=True, moves=moves)
    sampler._random = np.random.mtrand.RandomState(int(rng.integers(2 ** 31)))
    nst = int(np.ceil(nsteps / thin))
    sampler.run_mcmc(p0, nst, thin_by=thin, progress=progress)
    burn = int(burn_frac * nst)
    post = sampler.get_chain(discard=burn)          # (nst-burn, nw, ndim), thinned
    del sampler.backend.chain                        # keep the footprint small
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tau = emcee.autocorr.integrated_time(post, tol=0) * thin
    flat = post.reshape(-1, model.ndim).astype(np.float32)
    del post

    samples = {"H2O": np.zeros(len(flat))}
    for i, s in enumerate(model.species[1:]):
        samples[s] = flat[:, i].astype(np.float64)
    kw = flat[:, -1].astype(np.float64) if wall else None
    if analytic_sens:
        e = SENS_SD * rng.standard_normal((len(flat), K)) / LN10   # log10 s_i, prior draws
        for i, s in enumerate(model.species[1:]):
            samples[s] = samples[s] - e[:, i + 1] + e[:, 0]
        if wall:
            kw = kw - e[:, model.h2] + e[:, 0]
    derived = {}
    if "H2" in samples and "CH4" in samples:
        derived["CH4/H2"] = samples["CH4"] - samples["H2"]
    if "H2" in samples and "CO2" in samples:
        derived["CO2/H2"] = samples["CO2"] - samples["H2"]
    if "CH4" in samples and "CO2" in samples:
        derived["CH4/CO2"] = samples["CH4"] - samples["CO2"]

    def summ(v):
        q = np.percentile(v, [2.5, 16, 50, 84, 97.5])
        return dict(median=q[2], lo68=q[1], hi68=q[3], lo95=q[0], hi95=q[4])

    out = dict(
        species=model.species,
        samples=samples,
        derived=derived,
        summary={k: summ(v) for k, v in {**samples, **derived}.items() if k != "H2O"},
        mle={s: x_mle[i] for i, s in enumerate(model.species[1:])},
        map=dict(zip(model.names, x_map)),
        param_names=model.names,
        flat=flat,
        diagnostics=dict(
            acceptance=float(np.mean(sampler.acceptance_fraction)),
            tau=dict(zip(model.names, tau)),
            tau_max=float(np.nanmax(tau)),
            steps_post_burn=int((nst - burn) * thin),
            steps_over_tau=float((nst - burn) * thin / np.nanmax(tau)),
            nwalkers=nw, ndim=model.ndim, nsteps=nst * thin,
            runtime_s=time.time() - t0,
            n_bad_init=n_bad_init, map_newton_iters=r2['nit'],
            xsec_sources=dict(zip(species, src)), sens_mode=sens_mode if vary_sens else "off",
            perturbed_peaks=model.pert_label,
        ),
    )
    if wall:
        out["kwall"] = kw
        out["summary"]["log10_kwall"] = summ(kw)
    return out


def simulate(composition, channels, species, patterns_csv, xsec_csv=None, peak18=1e6,
             bkg=5.0, rng=None, perturb=True, kwall=None, noise=True):
    """Synthetic spectrum, one row per channel (simulate_rows with expo = 1)."""
    return simulate_rows(composition, channels, None, species, patterns_csv, xsec_csv,
                         peak18=peak18, bkg=bkg, rng=rng, perturb=perturb, kwall=kwall,
                         noise=noise)


def simulate_rows(composition, ch, expo, species, patterns_csv=None, xsec_csv=None,
                  sens_csv=None, F=None, peak18=1e6, bkg=5.0, rng=None, perturb=True,
                  kwall=None, noise=True):
    """Generate a synthetic spectrum (written for this implementation only).

    composition : {species: n/n_H2O}; species of the library not listed are absent.
    ch, expo    : per-row m/z and exposure (expo None -> 1); bkg scalar or per row.
    perturb     : draw slope, sensitivities and pattern multipliers from the fitter priors.
    The amplitude is set so that the noiseless signal summed over the m/z 18 rows equals
    peak18.  Returns (y, B, truth) where truth has the parameter vector and log10 ratios.
    """
    rng = np.random.default_rng(rng)
    if sens_csv is not None:
        pats = load_patterns(sens_csv, species)
        sig, _ = load_sens(sens_csv, species)
    else:
        pats = load_patterns(patterns_csv, species)
        sig, _ = load_xsec(xsec_csv, species)
    ch = np.asarray(ch, int)
    Bv = np.broadcast_to(np.asarray(bkg, float), ch.shape).copy()
    model = Model(ch, Bv, species, pats, dict(zip(species, sig)), wall=kwall is not None,
                  expo=expo, F=F)
    K = model.K
    th = np.zeros(model.ndim)
    for i, s in enumerate(model.species[1:]):
        v = composition.get(s, 0.0)
        th[i] = np.log10(v) if v > 0 else -30.0   # effectively absent
    if perturb:
        th[K] = rng.normal(0, SLOPE_SD)
        th[K + 1:K + 1 + K] = rng.standard_normal(K)
        th[2 * K + 1:2 * K + 1 + len(model.pert)] = rng.standard_normal(len(model.pert))
    if kwall is not None:
        th[-1] = np.log10(kwall)
    th[K - 1] = 0.0
    j18 = np.where(model.ch == 18)[0]
    s18 = (model.expected(th)[0][j18] - Bv[j18]).sum()
    th[K - 1] = np.log10(peak18 / s18)
    lam = model.expected(th)[0]
    y = rng.poisson(lam).astype(float) if noise else lam.copy()
    truth = {s: np.log10(composition[s]) for s in composition if s != "H2O"}
    if "CH4" in composition and "H2" in composition:
        truth["CH4/H2"] = truth["CH4"] - truth["H2"]
    return y, model.B.copy(), dict(log10=truth, theta=th, names=model.names, lam=lam)
