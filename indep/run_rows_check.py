"""Noisy synthetic check of fit_rows: duplicate channels (two counters with different
exposure), INMS sensitivities from data/fragpatterns_inms_pds.csv, ram factors F.
Usage: python indep/run_rows_check.py N NSTEPS OUT.jsonl"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fit_mcmc as fm  # noqa: E402

PDS = os.path.join(HERE, "..", "data", "fragpatterns_inms_pds.csv")
LIB = ["H2O", "H2", "CH4", "CO2", "NH3", "CO", "N2", "HCN", "C2H2", "C2H4", "C2H6"]
MINOR = ["HCN", "C2H2", "CO", "N2"]
KEYS = ["H2", "CH4", "CO2", "NH3", "CH4/H2"]
F = {"H2O": 1.0, "H2": 1.4, "CH4": 1.2, "CO2": 0.9, "NH3": 1.1}


def main():
    n, nsteps, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    done = {json.loads(l)["seed"] for l in open(out)} if os.path.exists(out) else set()
    ch = np.concatenate([np.arange(1, 100), np.arange(1, 100)])
    expo = np.concatenate([np.ones(99), np.full(99, 0.05)])
    for seed in range(2000, 2000 + n):
        if seed in done:
            continue
        rng = np.random.default_rng(seed)
        comp = {"H2O": 1.0}
        for s in ["H2", "CH4", "CO2", "NH3"]:
            comp[s] = 10 ** rng.uniform(np.log10(3e-4), np.log10(2e-2))
        for s in rng.choice(MINOR, size=2, replace=False):
            comp[str(s)] = 10 ** rng.uniform(-5, np.log10(3e-3))
        y, B, tr = fm.simulate_rows(comp, ch, expo, LIB, sens_csv=PDS, F=F, peak18=1e6,
                                    bkg=5.0, rng=rng)
        t = time.time()
        r = fm.fit_rows(ch, y, B, expo, LIB, sens_csv=PDS, F=F, nsteps=nsteps, seed=seed)
        d = r["diagnostics"]
        rec = dict(seed=seed, comp=comp, truth={k: tr["log10"][k] for k in KEYS},
                   summary={k: r["summary"][k] for k in KEYS}, acc=d["acceptance"],
                   tau_max=d["tau_max"], steps_over_tau=d["steps_over_tau"],
                   runtime_s=time.time() - t, nwalkers=d["nwalkers"], ndim=d["ndim"])
        with open(out, "a") as fh:
            fh.write(json.dumps(rec, default=float) + "\n")
        print(seed, f"{rec['runtime_s']:.0f}s acc={rec['acc']:.2f} tau={rec['tau_max']:.0f}", flush=True)


if __name__ == "__main__":
    main()
