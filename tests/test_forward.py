import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from library import MMAX, Library, densities_from_c, design, perturb_library  # noqa: E402
from fit_mc import lrt, poisson_mle  # noqa: E402


def toy_lib():
    sp = ["H2O", "CH4", "CO2", "H2"]
    P = np.zeros((4, MMAX))
    P[0, [18, 17, 16, 2, 1]] = [1, .21, .01, .005, .002]
    P[1, [16, 15, 14, 13, 12, 1, 2]] = [1, .86, .16, .08, .03, .03, .01]
    P[2, [44, 28, 16, 12, 22, 45]] = [1, .1, .1, .09, .02, .012]
    P[3, [2, 1]] = [1, .02]
    P /= P.sum(axis=1, keepdims=True)
    return Library(sp, P, np.array([2.3, 3.5, 4.3, 1.0]))


CH = np.arange(1, 50)


def test_patterns_normalised_after_perturb():
    lib = toy_lib()
    pl, s = perturb_library(lib, np.random.default_rng(1))
    assert np.allclose(pl.P.sum(axis=1), 1.0)
    # base peaks keep their position
    assert all(np.argmax(pl.P[k]) == np.argmax(lib.P[k]) for k in range(4))
    # zero channels stay zero (no invented peaks)
    assert np.all((pl.P > 0) == (lib.P > 0))
    assert s.shape == (4,) and np.all(s > 0)


def test_noiseless_recovery_exact():
    lib = toy_lib()
    n = np.array([1.0, 2e-3, 5e-3, 9e-3])
    X = design(lib, CH)
    c = n * lib.sigma * 1e6
    B = np.full(CH.size, 3.0)
    y = B + X @ c  # noiseless, non-integer allowed
    chat, _ = poisson_mle(y, X, B)
    r = densities_from_c(chat, lib)
    assert np.allclose(r, n, rtol=1e-4)


def test_cross_section_scaling():
    lib = toy_lib()
    c = np.array([2.3, 3.5, 4.3, 1.0])  # equal densities times sigma
    assert np.allclose(densities_from_c(c, lib), 1.0)


def test_lrt_zero_for_absent_species():
    lib = toy_lib()
    rng = np.random.default_rng(0)
    n = np.array([1.0, 0.0, 5e-3, 9e-3])
    X = design(lib, CH)
    B = np.full(CH.size, 3.0)
    lam = B + X @ (n * lib.sigma * 1e6)
    stats = [lrt(rng.poisson(lam), X, B, 1) for _ in range(50)]
    assert np.median(stats) < 2.0


def test_mle_init_units_regression():
    """Bug 2026-12-13: default init was in c-units; with large column sums the fit collapsed to 0."""
    X = np.array([[4.4e1, 1.0e5, 0, 0], [3.4e4, 0, 0, 0], [0, 0, 1.2e3, 2.1e4], [0, 0, 3.4e4, 0]])
    B = np.array([7.0, 3.6, 1.7, 0.0])
    y = np.array([192.0, 16341, 28, 52])
    c, _ = poisson_mle(y, X, B)
    assert c[0] > 0 and c[1] > 0 and c[2] > 0
    lam = B + X @ c
    assert abs(lam[1] - y[1]) / y[1] < 1e-3


def test_mle_zero_background_row_regression():
    """A9: a row with y > 0, B = 0 and its only species started near zero must not stall the fit
    (found by the C1splice control: OSNB H2 and CO2 fitted as 0 despite clear counts)."""
    X = np.array([[44.26, 1.0095e5, 0, 0], [3.364e4, 0, 0, 0], [0, 0, 1238.1, 21106.0], [0, 0, 3.357e4, 0]])
    y = np.array([86.0, 16158.0, 3.0, 3.0])
    B = np.array([6.969, 3.556, 1.724, 0.0])
    c, L = poisson_mle(y, X, B)
    assert c[1] > 3e-4 and c[2] > 3e-5
    c_hand = np.array([0.4815, 5.714e-4, 8.94e-5, 0.0])
    lam = B + X @ c_hand
    assert L >= float((y * np.log(lam) - lam).sum()) - 1e-6
