"""Affholder et al. 2021 (Nat. Astron. 5:805) model likelihoods, re-implemented on their outputs.

Observables (all as in their data_setup_script.py): FH2, FCH4 in mol/yr (plume-source flux of the
simulated hotspot x seconds per year) and R1 = H2:CH4 (mol ratio). Their likelihoods work in log10.

Models (labels as their tablegen):
    0 = H-bar  uninhabitable          -> abiotic composition (H2_ab, CH4_ab)
    1 = H_ab   habitable, uninhabited -> abiotic composition
    2 = B      inhabited              -> biotic composition (H2, CH4)

Main entry points
    load_raw(path)                      their core_batch_000raw.csv (or our rerun chunks)
    tablegen_labels(raw, PIH, seed)     their model assignment, vectorised, same RNG stream
    log_observables(raw, labels)        (N,3) log10 [FH2, FCH4, R1] per their Ffun/R1fun
    box_likelihood(...)                 verbatim their Likelihood() (1-D KDE integrated over the box)
    ModelKDE / posterior_likelihood     swap the uniform box for posterior draws of (R1, FH2, FCH4)
"""
import io
import pickle

import numpy as np
import pandas as pd
import scipy.integrate as scint
from scipy import stats

YR = 60 * 60 * 24 * 365
VARS = ('FH2', 'FCH4', 'R1')  # their var_order

# Their observation box (data/observations/observations.csv), linear units.
OBS_BOX = {'R1': (1.3333333333333335, 13.999999999999998),
           'FH2': (2522880000.0, 8830080000.0),
           'FCH4': (630720000.0, 1892160000.0)}
LOG_OBS_BOX = {k: (np.log10(a), np.log10(b)) for k, (a, b) in OBS_BOX.items()}
MODEL_NAMES = {0: 'Hbar', 1: 'Hab', 2: 'B'}


# ----------------------------------------------------------------------------- loading
def load_raw(path):
    """Their raw simulation table (sep ';', index col) or our rerun csv (sep ',')."""
    with open(path) as f:
        head = f.readline()
    if ';' in head:
        return pd.read_csv(path, sep=';', index_col=0)
    return pd.read_csv(path)


class _NumpyOnlyUnpickler(pickle.Unpickler):
    """Load their object .npy dicts without executing arbitrary globals."""
    OK = {('numpy.core.multiarray', '_reconstruct'), ('numpy._core.multiarray', '_reconstruct'),
          ('numpy', 'ndarray'), ('numpy', 'dtype'),
          ('numpy.core.multiarray', 'scalar'), ('numpy._core.multiarray', 'scalar')}

    def find_class(self, module, name):
        if (module, name) not in self.OK:
            raise pickle.UnpicklingError(f'blocked global {module}.{name}')
        module = module.replace('numpy.core.', 'numpy._core.')
        return super().find_class(module, name)


def safe_load_npy(path):
    """np.load for their files; object arrays go through the numpy-only unpickler."""
    try:
        return np.load(path, allow_pickle=False)
    except ValueError:
        b = open(path, 'rb').read()
        major = b[6]
        hl = int.from_bytes(b[8:10], 'little') if major == 1 else int.from_bytes(b[8:12], 'little')
        off = (10 if major == 1 else 12) + hl
        obj = _NumpyOnlyUnpickler(io.BytesIO(b[off:]), encoding='latin1').load()
        return obj.item() if isinstance(obj, np.ndarray) and obj.shape == () else obj


# ----------------------------------------------------------------------------- their pipeline
def habitable_mask(raw):
    """Their definition: biology changed the composition (H2 != H2_ab, compared in float32)."""
    return (raw['H2_ab'].values != raw['H2'].values)


def tablegen_labels(raw, PIH, seed=None, bmass_cutoff=0.0, n=None, rng=None):
    """Vectorised copy of data_setup_script.tablegen's labelling (training part).

    For each habitable row, in order, one np.random.rand() draw; inhabited iff draw < PIH and
    totB > minbmass. The legacy global RandomState gives the same stream for rand(k) as for k
    scalar calls, so seed=s reproduces np.random.seed(s) + their loop exactly.
    """
    if n is None:
        n = len(raw)
    totB_all = raw['totB'].values
    # their: minbmass = sort(totB[totB>0])[int(len(simulations)*cutoff)]  (len of the FULL table)
    minbmass = np.sort(totB_all[totB_all > 0])[int(len(raw) * bmass_cutoff)]
    hab = habitable_mask(raw)[:n]
    totB = totB_all[:n]
    if rng is None:
        rng = np.random.RandomState(seed) if seed is not None else np.random.RandomState()
    u = rng.rand(int(hab.sum()))
    inh = np.zeros(n, bool)
    hidx = np.flatnonzero(hab)
    inh[hidx] = (u < PIH) & (totB[hidx] > minbmass)
    lab = np.zeros(n, int)
    lab[hab] = 1
    lab[inh] = 2
    return lab


def observables(raw, biotic):
    """Linear (FH2, FCH4, R1) per their Ffun/R1fun; biotic is a bool mask (inhabited rows)."""
    biotic = np.asarray(biotic, bool)
    n = len(biotic)
    H2 = np.where(biotic, raw['H2'].values[:n], raw['H2_ab'].values[:n]).astype(np.float64)
    CH4 = np.where(biotic, raw['CH4'].values[:n], raw['CH4_ab'].values[:n]).astype(np.float64)
    return {'FH2': H2 * YR, 'FCH4': CH4 * YR, 'R1': H2 / CH4}


def log_observables(raw, labels):
    o = observables(raw, labels == 2)
    return np.column_stack([np.log10(o[v]) for v in VARS])


def box_likelihood(samples_1d, lo, hi, scale):
    """Verbatim logic of their Likelihood(): scale * integral of a Scott 1-D gaussian KDE over [lo, hi]."""
    Lfun = stats.gaussian_kde(np.asarray(samples_1d))
    e = (hi - lo) / 2
    xobs = (hi + lo) / 2
    NLi = scint.quad(lambda x: Lfun(x)[0] * scale, xobs - e, xobs + e)[0]  # [0]: scipy>=1.16 needs a scalar
    return min(NLi, 1.0)


def published_style_likelihoods(logobs, labels):
    """Their ED-Fig.5 numbers: per model, per variable, box likelihood scaled by P(model)."""
    out = {}
    for m in (0, 1, 2):
        sel = labels == m
        scale = sel.mean()
        out[MODEL_NAMES[m]] = {v: (box_likelihood(logobs[sel, j], *LOG_OBS_BOX[v], scale)
                                   if sel.sum() > 1 else 0.0)
                               for j, v in enumerate(VARS)}
    return out


# ----------------------------------------------------------------------------- posterior swap-in
class ModelKDE:
    """Gaussian KDEs (scipy, Scott bandwidth like theirs) of one model's simulated log10 observables.

    logsamples: (N,3) log10 [FH2, FCH4, R1]; weight: P(model) in the reference table (their 'scale').
    max_n: optional random subsample size for the joint KDE (speed); marginals use all samples.
    """

    def __init__(self, logsamples, weight=1.0, max_n=None, seed=0):
        self.x = np.asarray(logsamples, float)
        self.weight = float(weight)
        xj = self.x
        if max_n is not None and len(xj) > max_n:
            xj = xj[np.random.default_rng(seed).choice(len(xj), max_n, replace=False)]
        self.xj = xj
        # NB log10 R1 == log10 FH2 - log10 FCH4 exactly in their model, so the 3-D cloud is
        # degenerate (a plane). The joint KDE is therefore 2-D on (FH2, FCH4).
        self.joint = stats.gaussian_kde(xj[:, :2].T)
        self.marg = {v: stats.gaussian_kde(self.x[:, j]) for j, v in enumerate(VARS)}


def to_log_posterior(R1, FH2, FCH4):
    """Posterior draws in linear units (H2:CH4, mol/yr, mol/yr) -> (M,3) log10 in VARS order."""
    return np.column_stack([np.log10(np.asarray(FH2, float)), np.log10(np.asarray(FCH4, float)),
                            np.log10(np.asarray(R1, float))])


def posterior_likelihood(post_log, kde, variables=('FH2', 'FCH4'), joint=True, log_prior_density=None,
                         chunk=2000):
    """Likelihood of one model given posterior draws of the observables.

    Returns weight * mean_k p_model(x_k) [ / pi(x_k) ], with x_k the posterior draws in log10 space.

    Why this is the right swap: if the draws come from q(x) ∝ L(data|x) pi(x), then
    P(data | model) ∝ ∫ p_model(x) L(data|x) dx = Z * E_q[p_model(x)/pi(x)].
    Z is common to all models, so ratios between models are exact. With pi flat in log10 space
    (the default, log_prior_density=None) this is just the mean KDE density at the draws.

    Their box number for one variable equals width * mean density over uniform draws in the box,
    so pass uniform-in-box draws and multiply by the box width to recover it (see tests).

    post_log: (M,3) from to_log_posterior. variables: subset for marginal use (joint=False gives a dict
    of 1-D results per variable, matching their per-variable presentation; joint=True uses a
    KDE over `variables`, at most 2 of them: in their model log R1 = log FH2 - log FCH4 exactly, so
    any 3-variable joint density is singular. ('R1',) alone is the ratio-only test.
    log_prior_density: optional (M,) log pi(x_k) of the prior the posterior was sampled under
    (in log10-observable space). Draws are reweighted by 1/pi.
    """
    post_log = np.asarray(post_log, float)
    w = np.ones(len(post_log))
    if log_prior_density is not None:
        w = np.exp(-np.asarray(log_prior_density, float))
    idx = [VARS.index(v) for v in variables]
    if joint and len(idx) > 2:
        raise ValueError('R1 = FH2/FCH4 in the model: use at most two of (FH2, FCH4, R1) jointly')
    if not joint:
        return {v: kde.weight * float(np.mean(kde.marg[v](post_log[:, VARS.index(v)]) * w))
                for v in variables}
    if list(idx) == [0, 1]:
        k = kde.joint
    else:
        k = stats.gaussian_kde(kde.xj[:, idx].T)
    dens = np.concatenate([k(post_log[i:i + chunk, idx].T) for i in range(0, len(post_log), chunk)])
    return kde.weight * float(np.mean(dens * w))


def uniform_box_draws(n, seed=0, box=LOG_OBS_BOX):
    """Uniform draws in their log10 box, (n,3) in VARS order (the 'posterior' their method implies)."""
    rng = np.random.default_rng(seed)
    return np.column_stack([rng.uniform(*box[v], n) for v in VARS])


def box_volume(variables=VARS, box=LOG_OBS_BOX):
    return float(np.prod([box[v][1] - box[v][0] for v in variables]))
