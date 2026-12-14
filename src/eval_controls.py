"""Evaluate C1-C3 results against the frozen pass criteria. Writes results/controls_summary.json."""
import glob
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
summ = {}

for f in sorted(glob.glob(str(ROOT / "results/C1*_*.json"))):
    R = json.load(open(f))
    st = R["struct"]
    res = R["results"]
    out = {}
    for tg in res[0]["truth"]:
        tr = np.array([r["truth"][tg] for r in res])
        q = np.array([r["q"][tg] for r in res], dtype=float)
        # NaN quantiles come from +inf ratios (a zero denominator draw): upper -> +inf, lower -> -inf
        q[:, 2:] = np.where(np.isnan(q[:, 2:]), np.inf, q[:, 2:])
        q[:, :2] = np.where(np.isnan(q[:, :2]), -np.inf, q[:, :2])
        cov95 = np.mean((tr >= q[:, 0]) & (tr <= q[:, 4]))
        cov68 = np.mean((tr >= q[:, 1]) & (tr <= q[:, 3]))
        big = tr >= -3 if "/" not in tg else np.ones_like(tr, bool)
        bias = float(np.median(q[big, 2] - tr[big])) if big.any() else None
        width95 = float(np.median(q[:, 4] - q[:, 0]))
        ok = (0.90 <= cov95 <= 0.99) and (bias is None or abs(bias) < 0.1)
        out[tg] = dict(n=len(tr), cov95=round(float(cov95), 3), cov68=round(float(cov68), 3),
                       median_bias_dex=None if bias is None else round(bias, 3),
                       median_width95_dex=round(width95, 2), PASS=bool(ok))
    key = f"{Path(f).name.split('_')[0]} {st}" + (" preA9" if "preA9" in Path(f).name else "")
    summ[key] = out

thr = {}
# C2b (added control, A5): false-detection rate with out-of-library contaminants, at the C2 thresholds
for f in sorted(glob.glob(str(ROOT / "results/C2b_*.json"))):
    pass  # evaluated after thresholds below

for f in sorted(glob.glob(str(ROOT / "results/C2_*.json"))):
    R = json.load(open(f))
    st = R["struct"]
    res = sorted(R["results"], key=lambda r: r["seed"])
    half = len(res) // 2
    cal, test = res[:half], res[half:]
    out = {}
    thr[st] = {}
    for sp in res[0]["lrt"]:
        a = np.array([r["lrt"][sp] for r in cal])
        b = np.array([r["lrt"][sp] for r in test])
        t99 = float(np.percentile(a, 99))
        thr[st][sp] = t99
        fdr = float(np.mean(b > t99))
        out[sp] = dict(threshold_lrt99=round(t99, 2), test_false_rate=round(fdr, 4), PASS=bool(fdr <= 0.02))
    summ[f"C2 {st}"] = out

for f in sorted(glob.glob(str(ROOT / "results/C3_*.json"))):
    R = json.load(open(f))
    st = R["struct"]
    out = {}
    for r in R["results"]:
        key = f"{r['sp']}@{r['level']:.0e}"
        out.setdefault(key, []).append(r["lrt"] > thr.get(st, {}).get(r["sp"], np.inf))
    summ[f"C3 {st}"] = {k: round(float(np.mean(v)), 2) for k, v in sorted(out.items())}

for f in sorted(glob.glob(str(ROOT / "results/C2b_*.json"))):
    R = json.load(open(f))
    st = R["struct"]
    res = R["results"]
    out = {sp: dict(false_rate=round(float(np.mean([r["lrt"][sp] > thr[st][sp] for r in res])), 3),
                    PASS=bool(np.mean([r["lrt"][sp] > thr[st][sp] for r in res]) <= 0.02)) for sp in thr[st]}
    for sp in ("CH4", "CO2", "NH3", "H2"):
        tr = np.array([r["truth"][sp] for r in res]); q = np.array([r["q"][sp] for r in res])
        out[f"recovery_{sp}"] = dict(cov95=round(float(np.mean((tr >= q[:, 0]) & (tr <= q[:, 4]))), 3),
                                    median_bias_dex=round(float(np.median(q[tr >= -3, 2] - tr[tr >= -3])), 3))
    summ[f"C2b {st}"] = out

(ROOT / "results/controls_summary.json").write_text(json.dumps(summ, indent=1))
(ROOT / "results/detection_thresholds.json").write_text(json.dumps(thr, indent=1))
json.dump(summ, sys.stdout, indent=1)
