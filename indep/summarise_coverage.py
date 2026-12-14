"""Summarise coverage JSONL from run_coverage.py. Usage: python indep/summarise_coverage.py FILE"""
import json
import sys

import numpy as np

recs = [json.loads(l) for l in open(sys.argv[1])]
keys = ["H2", "CH4", "CO2", "NH3", "CH4/H2"]
print(f"N spectra = {len(recs)}")
print(f"{'quantity':8s} {'cov68':>6s} {'cov95':>6s} {'med bias':>9s} {'med |bias|':>10s} {'med 95% width':>13s}")
c68a = c95a = 0
for k in keys:
    t = np.array([r["truth"][k] for r in recs])
    s = [r["summary"][k] for r in recs]
    med = np.array([x["median"] for x in s])
    in68 = np.array([x["lo68"] <= tt <= x["hi68"] for x, tt in zip(s, t)])
    in95 = np.array([x["lo95"] <= tt <= x["hi95"] for x, tt in zip(s, t)])
    w95 = np.array([x["hi95"] - x["lo95"] for x in s])
    c68a += in68.sum(); c95a += in95.sum()
    print(f"{k:8s} {in68.mean():6.2f} {in95.mean():6.2f} {np.median(med - t):+9.3f} "
          f"{np.median(np.abs(med - t)):10.3f} {np.median(w95):13.3f}")
n = len(recs) * len(keys)
print(f"pooled   {c68a / n:6.2f} {c95a / n:6.2f}   (n = {n} intervals)")
acc = np.array([r["acc"] for r in recs]); tau = np.array([r["tau_max"] for r in recs])
sot = np.array([r["steps_over_tau"] for r in recs]); rt = np.array([r["runtime_s"] for r in recs])
print(f"acceptance median {np.median(acc):.3f} [{acc.min():.3f}, {acc.max():.3f}]")
print(f"tau_max median {np.median(tau):.0f} [{tau.min():.0f}, {tau.max():.0f}] steps; "
      f"post-burn steps/tau_max median {np.median(sot):.1f} [min {sot.min():.1f}]")
print(f"runtime per fit median {np.median(rt):.0f} s, total {rt.sum() / 60:.1f} min; "
      f"nwalkers {recs[0]['nwalkers']}, ndim {recs[0]['ndim']}")
