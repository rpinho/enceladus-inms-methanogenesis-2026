import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from energy import dG0, dG_from_plume, co2aq  # noqa: E402


def test_standard_dG():
    assert abs(dG0(298.15) - (-193.7)) < 0.2


def test_co2_fraction_monotone_in_pH():
    v = co2aq(np.array([8, 9, 10, 11]), 273.15)
    assert np.all(np.diff(v) < 0) and v[0] < 0.03


def test_waite_repro_M1():
    # E2-C: Waite 2017 nominal (H2 0.9%, CO2 0.55%, CH4/CO2 0.4) gives ~50-120 kJ/mol over pH 9-11
    a9 = -dG_from_plume(0.9 / 0.55, 0.4, 9, 273.15)
    a11 = -dG_from_plume(0.9 / 0.55, 0.4, 11, 273.15)
    assert 100 < a9 < 130 and 50 < a11 < 75
