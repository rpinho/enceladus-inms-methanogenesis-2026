"""Tests for the independent fitter (implementation B). Run: .venv/bin/python -m pytest indep -q"""
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fit_mcmc as fm  # noqa: E402

CSV = os.path.join(HERE, "..", "data", "fragpatterns_nist.csv")
XS = os.path.join(HERE, "..", "data", "ionization_xsec.csv")
CH = np.arange(1, 100)
SMALL = ["H2O", "H2", "CH4", "CO2", "NH3"]


def model(species=SMALL, **kw):
    pats = fm.load_patterns(CSV, species)
    sig, _ = fm.load_xsec(XS, species)
    return fm.Model(CH, np.full(len(CH), 5.0), species, pats, dict(zip(species, sig)), **kw)


def test_patterns_base_normalised():
    pats = fm.load_patterns(CSV, SMALL)
    for s, (mz, rel) in pats.items():
        assert rel.max() == pytest.approx(1.0)
        assert np.all(rel > 0)


def test_pattern_unit_sum_after_perturbation():
    m = model()
    rng = np.random.default_rng(0)
    th = np.zeros(m.ndim)
    th[:m.K - 1] = -60  # only H2O
    th[m.K - 1] = 0.0
    k0 = m.K + 1 + m.K
    th[k0:k0 + len(m.pert)] = 3 * rng.standard_normal(len(m.pert))
    sig = m.expected(th)[0] - 5.0
    # H2O total signal = A * sigma_H2O * s_H2O * (sum of renormalised pattern) = sigma_H2O
    assert sig.sum() == pytest.approx(m.sigma[0], rel=1e-10)


def test_cross_section_scaling():
    m = model()
    th = np.zeros(m.ndim)
    th[:m.K - 1] = -60
    th[m.species.index("CO2") - 1] = -2.0
    th[m.K - 1] = 6.0
    s1 = m.expected(th)[0] - 5.0
    m.sigma_eff = m.sigma_eff.copy()
    m.sigma_eff[m.species.index("CO2")] *= 2
    s2 = m.expected(th)[0] - 5.0
    assert (s2 - s1)[43] == pytest.approx(s1[43], rel=1e-9)   # m/z 44 is pure CO2
    assert (s2 - s1)[17] == pytest.approx(0.0, abs=1e-6)      # m/z 18 untouched


def test_transmission_reference_mass():
    m = model()
    th = np.zeros(m.ndim)
    th[m.K - 1] = 6.0
    a = m.expected(th)[0]
    th[m.K] = 0.3
    b = m.expected(th)[0]
    assert a[17] == pytest.approx(b[17])          # T(18) = 1
    assert b[43] > a[43]                         # positive slope boosts m/z 44


def test_fallback_xsec_labelled():
    sig, src = fm.load_xsec(None, SMALL)
    assert all(s.startswith("FALLBACK") for s in src)
    assert np.all(sig > 0)


def test_simulate_peak18():
    y, B, tr = fm.simulate({"H2O": 1, "CO2": 5e-3}, CH, SMALL, CSV, XS, rng=1, noise=False)
    assert y[17] - 5.0 == pytest.approx(1e6, rel=1e-9)


def test_noiseless_recovery_fixed_nuisance():
    comp = {"H2O": 1, "H2": 6e-3, "CH4": 2e-3, "CO2": 5e-3, "NH3": 8e-3}
    y, B, tr = fm.simulate(comp, CH, SMALL, CSV, XS, perturb=False, noise=False, rng=0)
    r = fm.fit(y, CH, B, SMALL, CSV, XS, nsteps=1500, seed=0,
               vary_patterns=False, vary_sens=False, vary_slope=False)
    for s in ["H2", "CH4", "CO2", "NH3"]:
        assert r["summary"][s]["median"] == pytest.approx(np.log10(comp[s]), abs=0.02)
        assert r["mle"][s] == pytest.approx(np.log10(comp[s]), abs=1e-3)
    assert r["summary"]["CH4/H2"]["median"] == pytest.approx(np.log10(2 / 6), abs=0.03)


def test_wall_option_runs():
    comp = {"H2O": 1, "H2": 1e-3, "CH4": 2e-3, "CO2": 5e-3, "NH3": 8e-3}
    y, B, tr = fm.simulate(comp, CH, SMALL, CSV, XS, rng=2, kwall=1e-2)
    r = fm.fit(y, CH, B, SMALL, CSV, XS, wall=True, nsteps=600, seed=1)
    assert "kwall" in r and "log10_kwall" in r["summary"]
    # H2 seen = plume H2 + wall -> plume H2 cannot exceed the total
    assert r["summary"]["H2"]["hi95"] < np.log10(1.1e-2) + 0.3


def test_xsec_units_are_angstrom2():
    # guards the bug where a "1e-16cm2" column was multiplied by 1e16
    sig, src = fm.load_xsec(XS, SMALL)
    assert np.all((sig > 0.5) & (sig < 10)), sig


def test_amplitude_inside_box_for_simulated_spectrum():
    y, B, tr = fm.simulate({"H2O": 1, "CO2": 5e-3}, CH, SMALL, CSV, XS, rng=3)
    m = model()
    logA = tr["theta"][m.K - 1]
    assert -10 < logA - np.log10(1e6 / m.sigma[0]) < 10


PDS = os.path.join(HERE, "..", "data", "fragpatterns_inms_pds.csv")


def rows_setup():
    # channels 1..60 twice (two counters, exposures 1.0 and 0.03), shuffled
    ch = np.concatenate([np.arange(1, 61), np.arange(1, 61)])
    expo = np.concatenate([np.ones(60), np.full(60, 0.03)])
    perm = np.random.default_rng(0).permutation(len(ch))
    return ch[perm], expo[perm]


def test_rows_duplicate_channels_and_expo():
    ch, expo = rows_setup()
    pats = fm.load_patterns(PDS, SMALL)
    sig, _ = fm.load_sens(PDS, SMALL)
    m = fm.Model(ch, 0.0, SMALL, pats, dict(zip(SMALL, sig)), expo=expo)
    th = np.zeros(m.ndim); th[:m.K - 1] = -2; th[m.K - 1] = 9
    lam = m.expected(th)[0]
    for c in (2, 16, 18, 44):
        a, b = np.where(ch == c)[0]
        assert lam[a] / lam[b] == pytest.approx(expo[a] / expo[b], rel=1e-12)


def test_sens_sigma_definition():
    import pandas as pd
    d = pd.read_csv(PDS)
    sig, _ = fm.load_sens(PDS, ["H2O"])
    h = d[d.species == "H2O"]
    assert sig[0] == pytest.approx(h["sens"].iloc[0] * h["rel_intensity"].sum())


def test_ram_factor_divides_density():
    pats = fm.load_patterns(PDS, SMALL)
    sig, _ = fm.load_sens(PDS, SMALL)
    m1 = fm.Model(CH, 5.0, SMALL, pats, dict(zip(SMALL, sig)))
    m2 = fm.Model(CH, 5.0, SMALL, pats, dict(zip(SMALL, sig)), F={"CO2": 2.0})
    th = np.zeros(m1.ndim); th[:m1.K - 1] = -60; th[m1.species.index("CO2") - 1] = -2; th[m1.K - 1] = 9
    th2 = th.copy(); th2[m1.species.index("CO2") - 1] = -2 - np.log10(2.0)
    assert np.allclose(m1.expected(th), m2.expected(th2))   # same counts, n_CO2 halved


def test_h2o_mz2_perturbed_below_1pct():
    m = fm.Model(CH, 5.0, SMALL, fm.load_patterns(PDS, SMALL), dict(zip(SMALL, fm.load_sens(PDS, SMALL)[0])))
    k = m.pert_label.index("H2O:2")
    assert m.pert_sig[k] == 0.5


def test_fit_rows_recovery_with_sens_and_F():
    ch, expo = rows_setup()
    F = {"CO2": 1.5, "NH3": 0.8}
    comp = {"H2O": 1, "H2": 6e-3, "CH4": 2e-3, "CO2": 5e-3, "NH3": 8e-3}
    y, B, tr = fm.simulate_rows(comp, ch, expo, SMALL, sens_csv=PDS, F=F, peak18=1e6,
                                bkg=5.0, rng=4, perturb=False, noise=False)
    r = fm.fit_rows(ch, y, B, expo, SMALL, sens_csv=PDS, F=F, nsteps=1500, seed=0,
                    vary_patterns=False, vary_sens=False, vary_slope=False)
    for s in ["H2", "CH4", "CO2", "NH3"]:
        assert r["mle"][s] == pytest.approx(np.log10(comp[s]), abs=2e-3)
        assert r["summary"][s]["median"] == pytest.approx(np.log10(comp[s]), abs=0.03)
