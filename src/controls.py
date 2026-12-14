"""Controls C1-C3 for implementation B (FREEZE.md).

usage: python src/controls.py C1|C2|C3 --n 500 --procs 4 --out work/
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fit_mc import fit_marginal, lrt  # noqa: E402
from libsetup import LIB_SPECIES, MINORS, get_library  # noqa: E402
from library import design  # noqa: E402
from synth import draw_composition, simulate  # noqa: E402

CHANNELS = np.arange(1, 100)
TARGETS = ["H2", "CH4", "CO2", "NH3"]


def _c1(seed, n_draws=100, h2o=1e6):
    rng = np.random.default_rng(seed)
    lib = get_library()
    n = draw_composition(lib, rng, minors_present=True)
    y, B, *_ = simulate(lib, n, CHANNELS, rng, h2o_peak_counts=h2o)
    dr = fit_marginal(y, CHANNELS, B, [lib], n_draws=n_draws, rng=rng)
    res = {"seed": seed, "truth": {}, "q": {}}
    with np.errstate(divide="ignore"):
        L = np.log10(np.maximum(dr, 1e-12))
    for sp in TARGETS:
        k = lib.index(sp)
        res["truth"][sp] = float(np.log10(n[k]))
        res["q"][sp] = np.percentile(L[:, k], [2.5, 16, 50, 84, 97.5]).tolist()
    r = L[:, lib.index("CH4")] - L[:, lib.index("H2")]
    res["truth"]["CH4/H2"] = float(np.log10(n[lib.index("CH4")] / n[lib.index("H2")]))
    res["q"]["CH4/H2"] = np.percentile(r, [2.5, 16, 50, 84, 97.5]).tolist()
    return res


def _c2(seed, h2o=1e6):
    rng = np.random.default_rng(seed)
    lib = get_library()
    n = draw_composition(lib, rng, minors_present=False)
    y, B, *_ = simulate(lib, n, CHANNELS, rng, h2o_peak_counts=h2o)
    X = design(lib, CHANNELS)
    return {"seed": seed, "lrt": {sp: lrt(y, X, B, lib.index(sp)) for sp in MINORS}}


def _c3(args, h2o=1e6):
    seed, sp, level = args
    rng = np.random.default_rng(seed)
    lib = get_library()
    n = draw_composition(lib, rng, minors_present=False)
    n[lib.index(sp)] = level
    y, B, *_ = simulate(lib, n, CHANNELS, rng, h2o_peak_counts=h2o)
    X = design(lib, CHANNELS)
    return {"seed": seed, "sp": sp, "level": level, "lrt": lrt(y, X, B, lib.index(sp))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("which")
    ap.add_argument("--n", type=int, default=500)
    ap.add_argument("--procs", type=int, default=1)
    ap.add_argument("--seed0", type=int, default=0)
    ap.add_argument("--out", default="work")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(exist_ok=True, parents=True)
    t0 = time.time()
    with Pool(a.procs) as pool:
        if a.which == "C1":
            res = pool.map(_c1, range(a.seed0, a.seed0 + a.n), chunksize=4)
        elif a.which == "C2":
            res = pool.map(_c2, range(a.seed0, a.seed0 + a.n), chunksize=8)
        elif a.which == "C3":
            jobs = [(a.seed0 + 1000 * i + j, sp, lv) for i, sp in enumerate(MINORS)
                    for lv in (1e-4, 3e-4, 1e-3) for j in range(a.n)]
            res = pool.map(_c3, jobs, chunksize=8)
        else:
            raise SystemExit("unknown control")
    fn = out / f"{a.which}_seed{a.seed0}_n{a.n}.json"
    fn.write_text(json.dumps({"species": LIB_SPECIES, "elapsed_s": time.time() - t0, "results": res}))
    print(fn, f"{time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
