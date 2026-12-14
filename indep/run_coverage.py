"""Coverage study for the independent fitter. One process; one JSON line per spectrum.

Usage: .venv/bin/python indep/run_coverage.py N_SPECTRA NSTEPS OUT.jsonl [first_seed]
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fit_mcmc as fm  # noqa: E402

CSV = os.path.join(HERE, "..", "data", "fragpatterns_nist.csv")
XS = os.path.join(HERE, "..", "data", "ionization_xsec.csv")
BASE = ["H2O", "H2", "CH4", "CO2", "NH3", "CO", "N2", "HCN", "C2H2", "C2H4", "H2S", "CH3OH"]
OPT = ["C2H6", "H2CO", "O2"]
MINOR = ["HCN", "C2H2", "CO", "N2", "H2S", "CH3OH"]
KEYS = ["H2", "CH4", "CO2", "NH3", "CH4/H2"]


def library():
    import pandas as pd
    have = set(pd.read_csv(CSV)["species"])
    return BASE + [s for s in OPT if s in have]


def main():
    n, nsteps, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    first = int(sys.argv[4]) if len(sys.argv) > 4 else 1000
    lib = library()
    ch = np.arange(1, 100)
    done = set()
    if os.path.exists(out):
        done = {json.loads(l)["seed"] for l in open(out)}
    for seed in range(first, first + n):
        if seed in done:
            continue
        rng = np.random.default_rng(seed)
        comp = {"H2O": 1.0}
        for s in ["H2", "CH4", "CO2", "NH3"]:
            comp[s] = 10 ** rng.uniform(np.log10(3e-4), np.log10(2e-2))
        for s in rng.choice(MINOR, size=3, replace=False):
            comp[str(s)] = 10 ** rng.uniform(-5, np.log10(3e-3))
        y, B, tr = fm.simulate(comp, ch, lib, CSV, XS, peak18=1e6, bkg=5.0, rng=rng)
        t = time.time()
        r = fm.fit(y, ch, B, lib, CSV, XS, nsteps=nsteps, seed=seed)
        d = r["diagnostics"]
        rec = dict(seed=seed, comp=comp, truth={k: tr["log10"][k] for k in KEYS},
                   summary={k: r["summary"][k] for k in KEYS + [s for s in comp if s in MINOR]},
                   acc=d["acceptance"], tau_max=d["tau_max"], steps_over_tau=d["steps_over_tau"],
                   runtime_s=time.time() - t, nwalkers=d["nwalkers"], ndim=d["ndim"])
        with open(out, "a") as fh:
            fh.write(json.dumps(rec, default=float) + "\n")
        print(seed, f"{rec['runtime_s']:.0f}s acc={rec['acc']:.2f} tau={rec['tau_max']:.0f}", flush=True)


if __name__ == "__main__":
    main()
