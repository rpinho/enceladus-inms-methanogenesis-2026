"""E2-C: reproduce Waite 2017 affinity (50-120 kJ/mol at pH 9-11, 273 K) from Table 1 ranges. No data."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from energy import dG_from_plume, dG0

rng = np.random.default_rng(1)
N = 20000
h2 = rng.uniform(0.4, 1.4, N); co2 = rng.uniform(0.3, 0.8, N)
print(f"dG0(273.15)={dG0(273.15):.1f}  dG0(298.15)={dG0(298.15):.1f} kJ/mol")
for mp in ("M1", "M2"):
    for pH in (9, 10, 11, 12):
        # Waite fixed CH4/CO2 = 0.4
        g = dG_from_plume(h2 / co2, 0.4, pH, 273.15, mapping=mp)
        print(mp, pH, "affinity range (kJ/mol, 2.5-97.5%):", np.round(-np.percentile(g, [97.5, 2.5]), 1))
