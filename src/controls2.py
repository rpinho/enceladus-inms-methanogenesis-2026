"""Controls C1-C3 on the real row structures (FREEZE + A2.8).

usage: python -I src/controls2.py C1 --struct E14-csn --n 300 --procs 3
structs: E14-csn, E17-csn, E18-csn, E21-csn, E21-osnb
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
warnings.filterwarnings("ignore")
from fit2 import fit_spectrum, lrt_rows, simulate_rows  # noqa: E402
from inmslib import MINORS, csn_inms, csn_nist, osnb, osnb_extra  # noqa: E402
from spectra import build  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
_S = {}


def struct(name):
    if name not in _S:
        fly, src = name.split("-")
        _S[name] = (build(fly, src), src)
    return _S[name]


def lib_for(src):
    return osnb() if src == "osnb" else csn_inms()


def compo(lib, src, rng, minors=True):
    n = np.zeros(len(lib.species))
    for k, sp in enumerate(lib.species):
        if sp == "H2O":
            n[k] = 1.0
        elif src == "osnb":
            n[k] = 10 ** {"H2": rng.uniform(-3, -1.7), "CO2": rng.uniform(-3, -2), "M28": rng.uniform(-3.5, -2.5)}[sp]
        elif sp in ("H2", "CH4", "CO2", "NH3"):
            n[k] = 10 ** rng.uniform(-3.5, -1.7)
        elif sp in ("CO", "N2"):
            n[k] = 10 ** rng.uniform(-4, -2.5)
        else:
            n[k] = 10 ** rng.uniform(-5, np.log10(3e-2)) if minors else 0.0
    return n


def c1(args):
    seed, name, n_draws, mix = (args + (False,))[:4]
    rng = np.random.default_rng(seed)
    spec, src = struct(name)
    lib = lib_for(src)
    ex = osnb_extra if src == "osnb" else None
    n = compo(lib, src, rng)
    syn = simulate_rows(spec, lib, src, n, rng, extra=ex)
    libs = [lib, csn_nist()] if (mix and src == "csn") else [lib]
    d = fit_spectrum(syn, libs, src, n_draws=n_draws, rng=rng, extra=ex)
    L = np.log10(np.maximum(d, 1e-12))
    tg = ["H2", "CO2"] if src == "osnb" else ["H2", "CH4", "CO2", "NH3"]
    out = {"seed": seed, "truth": {}, "q": {}}
    for sp in tg:
        k = lib.index(sp)
        out["truth"][sp] = float(np.log10(n[k]))
        out["q"][sp] = np.percentile(L[:, k], [2.5, 16, 50, 84, 97.5]).tolist()
    if src != "osnb":
        r = L[:, lib.index("CH4")] - L[:, lib.index("H2")]
        out["truth"]["CH4/H2"] = out["truth"]["CH4"] - out["truth"]["H2"]
        out["q"]["CH4/H2"] = np.percentile(r, [2.5, 16, 50, 84, 97.5]).tolist()
    return out


def c2(args):
    seed, name = args
    rng = np.random.default_rng(seed)
    spec, src = struct(name)
    lib = lib_for(src)
    n = compo(lib, src, rng, minors=False)
    syn = simulate_rows(spec, lib, src, n, rng)
    return {"seed": seed, "lrt": {sp: lrt_rows(syn, lib, lib.index(sp)) for sp in MINORS}}


def c3(args):
    seed, name, sp, level = args
    rng = np.random.default_rng(seed)
    spec, src = struct(name)
    lib = lib_for(src)
    n = compo(lib, src, rng, minors=False)
    n[lib.index(sp)] = level
    syn = simulate_rows(spec, lib, src, n, rng)
    return {"seed": seed, "sp": sp, "level": level, "lrt": lrt_rows(syn, lib, lib.index(sp))}


CONTAM = ["C2H3CN", "C2H5CN", "C2HCN", "C2N2", "C4H2", "C4H6", "C6H6", "CH2CCH2", "CH3CCH", "CH3CN",
          "C2H5OH", "CH3CHO", "HCOOH"]


def c2b(args):
    """Added control (disclosed): null for library minors, with 3-5 OUT-OF-LIBRARY contaminants
    (log-uniform 3e-5..1e-3) in the generator. Also records CH4/NH3/CO2 recovery under contamination."""
    seed, name = args
    rng = np.random.default_rng(seed)
    spec, src = struct(name)
    lib = lib_for(src)
    glib = csn_inms(tuple(list(lib.species) + CONTAM))
    n = np.concatenate([compo(lib, src, rng, minors=False), np.zeros(len(CONTAM))])
    for sp in rng.choice(CONTAM, size=rng.integers(3, 6), replace=False):
        n[glib.index(sp)] = 10 ** rng.uniform(np.log10(3e-5), -3)
    syn = simulate_rows(spec, glib, src, n, rng)
    out = {"seed": seed, "lrt": {sp: lrt_rows(syn, lib, lib.index(sp)) for sp in MINORS},
           "contam": {sp: float(n[glib.index(sp)]) for sp in CONTAM if n[glib.index(sp)] > 0}}
    d = fit_spectrum(syn, [lib], src, n_draws=40, rng=rng)
    L = np.log10(np.maximum(d, 1e-12))
    out["truth"] = {sp: float(np.log10(n[lib.index(sp)])) for sp in ("CH4", "CO2", "NH3", "H2")}
    out["q"] = {sp: np.percentile(L[:, lib.index(sp)], [2.5, 16, 50, 84, 97.5]).tolist() for sp in ("CH4", "CO2", "NH3", "H2")}
    return out


def c1splice(args):
    """R1-referee control: the reported spliced ratio R = CH4/H2O (E21 CSN fit) / H2/H2O (E21 OSNB fit),
    both synthetic spectra drawn from ONE composition, each fitted with its own pipeline."""
    seed, n_draws = args
    rng = np.random.default_rng(seed)
    scsn, _ = struct("E21-csn"); sosn, _ = struct("E21-osnb")
    lc, lo = csn_inms(), osnb()
    n = compo(lc, "csn", rng)
    n[lc.index("H2")] = 10 ** rng.uniform(-3, -1.7)
    no = np.array([1.0, n[lc.index("H2")], n[lc.index("CO2")], n[lc.index("CO")] + n[lc.index("N2")]])
    yc = simulate_rows(scsn, lc, "csn", n, rng)
    yo = simulate_rows(sosn, lo, "osnb", no, rng, extra=osnb_extra)
    dc = fit_spectrum(yc, [lc], "csn", n_draws=n_draws, rng=rng)
    do = fit_spectrum(yo, [lo], "osnb", n_draws=n_draws, rng=rng, extra=osnb_extra)
    R = dc[:, lc.index("CH4")] / do[rng.permutation(len(do)), 1]
    L = np.log10(np.maximum(R, 1e-12))
    return {"seed": seed, "truth": {"CH4/H2": float(np.log10(n[lc.index("CH4")] / n[lc.index("H2")]))},
            "q": {"CH4/H2": np.percentile(L, [2.5, 16, 50, 84, 97.5]).tolist()}}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("which")
    ap.add_argument("--struct", default="E14-csn")
    ap.add_argument("--n", type=int, default=300)
    ap.add_argument("--draws", type=int, default=100)
    ap.add_argument("--procs", type=int, default=3)
    ap.add_argument("--seed0", type=int, default=0)
    a = ap.parse_args()
    t0 = time.time()
    if a.which in ("C1", "C1mix"):
        jobs, fn = [(a.seed0 + i, a.struct, a.draws, a.which == "C1mix") for i in range(a.n)], c1
    elif a.which == "C2":
        jobs, fn = [(a.seed0 + i, a.struct) for i in range(a.n)], c2
    elif a.which == "C1splice":
        jobs, fn = [(a.seed0 + i, a.draws) for i in range(a.n)], c1splice
        a.struct = "E21-splice"
    elif a.which == "C2b":
        jobs, fn = [(a.seed0 + i, a.struct) for i in range(a.n)], c2b
    elif a.which == "C3":
        jobs = [(a.seed0 + 100000 * k + 1000 * j + i, a.struct, sp, lv) for k, sp in enumerate(MINORS)
                for j, lv in enumerate((1e-4, 3e-4, 1e-3)) for i in range(a.n)]
        fn = c3
    else:
        raise SystemExit("unknown")
    with Pool(a.procs) as pool:
        res = pool.map(fn, jobs, chunksize=2)
    out = ROOT / "results" / f"{a.which}_{a.struct}_seed{a.seed0}_n{a.n}.json"
    out.write_text(json.dumps({"struct": a.struct, "elapsed_s": time.time() - t0, "results": res}))
    print(out, f"{time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
