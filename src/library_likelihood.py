"""R1 referee item 2: which fragmentation library do the real CSN spectra prefer?
Poisson log-likelihood at the MLE (nominal patterns) and the best over 200 nuisance draws, per library."""
import json, sys, warnings
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent)); warnings.filterwarnings("ignore")
from spectra import build
from inmslib import csn_inms, csn_nist
from fit2 import one_draw
ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(5)
out = {}
for fly in ("E14", "E17", "E18", "E21"):
    spec = build(fly, "csn")
    rec = {}
    for nm, lib in (("INMS", csn_inms()), ("NIST", csn_nist())):
        _, _, L0 = one_draw(spec, lib, "csn", rng, nominal=True, bootstrap=False, return_c=True)
        Ls = [one_draw(spec, lib, "csn", rng, bootstrap=False, return_c=True)[2] for _ in range(200)]
        rec[nm] = {"logL_nominal": L0, "logL_best_of_200_nuisance": float(np.max(Ls)), "logL_median_nuisance": float(np.median(Ls))}
    rec["dlogL_INMS_minus_NIST_nominal"] = rec["INMS"]["logL_nominal"] - rec["NIST"]["logL_nominal"]
    rec["dlogL_INMS_minus_NIST_best"] = rec["INMS"]["logL_best_of_200_nuisance"] - rec["NIST"]["logL_best_of_200_nuisance"]
    out[fly] = rec
    print(fly, {k: round(v, 1) for k, v in rec.items() if k.startswith("d")})
(ROOT / "results/library_likelihood.json").write_text(json.dumps(out, indent=1))
