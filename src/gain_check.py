"""Empirical INMS C1/C2 gain: pooled sums over IPs selected on C1 rate only (no selection bias on C2)."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from spectra import IP, load, select


def pooled_gain(flys=("E14", "E17", "E18", "E21"), lo=5e4, hi=2e6):
    s1 = s2 = 0.0
    for f in flys:
        r = select(load(f), "csn")
        rate = r["c1counts"] / (IP * np.maximum(r["coadd_cnt"], 1))
        s = (rate >= lo) & (rate < hi)
        s1 += r["c1counts"][s].sum(); s2 += r["c2counts"][s].sum()
    return s1 / s2, s1 / s2 / np.sqrt(s2)


if __name__ == "__main__":
    print("pooled C1/C2 = %.0f +/- %.0f" % pooled_gain())
