"""C5 (FREEZE): background-window spectra fitted as if plume. 'Plume' = -15..-10 min, background = -10..-5 min,
flat exposure. No minor species should pass the detection rule; majors should be consistent with zero signal."""
import json, sys, warnings
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent)); warnings.filterwarnings("ignore")
from spectra import Spectrum, load, select, calibrated_rate
from inmslib import csn_inms, MINORS
from fit2 import lrt_rows, design_rows
from fit_mc import poisson_mle
ROOT = Path(__file__).resolve().parents[1]
thr = json.load(open(ROOT / "results/detection_thresholds.json"))
out = {}
for fly in ("E14", "E17", "E18", "E21"):
    r = select(load(fly), "csn"); rate, cnt, dt = calibrated_rate(r)
    m = np.round(r["mass_per_charge"]).astype(int); t = r["time_ca"]
    P = (t >= -15 * 60e3) & (t < -10 * 60e3); Bw = (t >= -10 * 60e3) & (t < -5 * 60e3)
    rows = []
    for mm in np.unique(m[P]):
        s = P & (m == mm); b = Bw & (m == mm)
        if not b.any(): continue
        brate = r["c1counts"][b].sum() / dt[b].sum()
        rows.append((mm, 1, r["c1counts"][s].sum(), dt[s].sum(), brate * dt[s].sum(), s.sum()))
    a = np.array(rows, float)
    sp = Spectrum(f"{fly}-C5", a[:, 0].astype(int), a[:, 1].astype(int), a[:, 2], a[:, 3], a[:, 4], a[:, 5].astype(int), (-900, -600), 7.5, 0.0)
    lib = csn_inms()
    X = design_rows(lib, sp); c, _ = poisson_mle(sp.y, X, sp.B)
    t_ = thr["E21-csn" if fly == "E21" else "E14-csn"]
    det = {s_: lrt_rows(sp, lib, lib.index(s_)) for s_ in MINORS}
    out[fly] = {"total_counts": float(sp.y.sum()), "total_bkg_expected": float(sp.B.sum()),
                "chi2_null_pearson": float((((sp.y - sp.B) ** 2) / np.maximum(sp.B, 1)).sum()), "n_rows": int(len(sp.y)),
                "minor_lrt": {k: round(v, 2) for k, v in det.items()},
                "minor_detected": [k for k, v in det.items() if v > t_[k]],
                "fitted_signal_counts_by_species": {s_: float((X[:, k] * c[k]).sum()) for k, s_ in enumerate(lib.species) if c[k] > 0}}
(ROOT / "results/C5_scrambled.json").write_text(json.dumps(out, indent=1))
for k, v in out.items(): print(k, "counts", v["total_counts"], "bkg", round(v["total_bkg_expected"]), "detected:", v["minor_detected"], {a: round(b) for a, b in v["fitted_signal_counts_by_species"].items()})
