import sys
from pathlib import Path
import pytest
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))


@pytest.mark.skipif(not (ROOT / "work/l1a_E14.npz").exists(), reason="needs extracted L1A (src/extract.py)")
def test_empirical_gain_inside_nuisance_range():
    from gain_check import pooled_gain
    g, e = pooled_gain()
    assert 4460 - 2 * e <= g <= 5700 + 2 * e
    assert g > 1500 * 2  # trap: a 1,500 gain would cut saturated water by >2x
