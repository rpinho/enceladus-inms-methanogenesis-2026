"""R2 referee 3f: the A9 optimiser must reach at least the old optimiser's logL on the nuisance draws that
feed the real intervals. Old fitter = fit_mc.py at commit before A9 (kept as src/fit_mc_preA9.py)."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fit_mc, fit_mc_preA9
from spectra import build
from inmslib import csn_inms, csn_nist, osnb, osnb_extra
from fit2 import design_rows
from library import perturb_library
ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(11)
out = {}
for fly, src, libs in [("E21", "osnb", [osnb()]), ("E14", "csn", [csn_inms(), csn_nist()]), ("E17", "csn", [csn_inms(), csn_nist()]),
                       ("E18", "csn", [csn_inms(), csn_nist()]), ("E21", "csn", [csn_inms(), csn_nist()])]:
    sp = build(fly, src, drop_spikes_m2=(src == "osnb"))
    d = []
    for k in range(200):
        lib, _ = perturb_library(libs[k % len(libs)], rng)
        X = design_rows(lib, sp, rng.normal(0, 0.1))
        for y in (sp.y, rng.poisson(sp.y).astype(float)):        # real counts and a bootstrap-like resample
            _, Lo = fit_mc_preA9.poisson_mle(y, X, sp.B)
            _, Ln = fit_mc.poisson_mle(y, X, sp.B)
            d.append(Ln - Lo)
    d = np.array(d)
    out[f"{fly}-{src}"] = {"n": int(d.size), "min_dlogL_new_minus_old": float(d.min()), "max": float(d.max()),
                           "frac_new_worse_by_1e-3": float(np.mean(d < -1e-3)), "frac_new_better_by_1e-3": float(np.mean(d > 1e-3))}
    print(fly, src, out[f"{fly}-{src}"])
(ROOT / "results/mle_compare.json").write_text(json.dumps(out, indent=1))
