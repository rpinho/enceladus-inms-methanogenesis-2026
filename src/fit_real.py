"""Real-data fits (run only after controls pass). Writes results/real_*.npz and results/real_summary.json.

usage: python -I src/fit_real.py [--draws 400]
"""
from __future__ import annotations

import argparse
import json
import sys
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
warnings.filterwarnings("ignore")
from fit2 import fit_spectrum, lrt_rows  # noqa: E402
from inmslib import MINORS, csn_inms, csn_nist, osnb, osnb_extra  # noqa: E402
from spectra import build  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
CSN = ["E14", "E17", "E18", "E21"]
PCT = [2.5, 16, 50, 84, 97.5]


def summarize(d, lib, species):
    return {sp: np.percentile(d[:, lib.index(sp)], PCT).tolist() for sp in species}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--draws", type=int, default=400)
    ap.add_argument("--seed", type=int, default=20261213)
    ap.add_argument("--tag", default="")
    ap.add_argument("--nogain", action="store_true", help="A2.2 as written: fixed archive gain")
    a = ap.parse_args()
    import fit2
    fit2.USE_GAIN_NUISANCE = not a.nogain
    rng = np.random.default_rng(a.seed)
    out = {"draws": a.draws, "seed": a.seed}
    thr = json.load(open(ROOT / "results/detection_thresholds.json"))

    # ---- OSNB (E21): H2/H2O, CO2/H2O ----
    osn = {}
    variants = {"primary": dict(drop_spikes_m2=True), "spikes_kept": dict(drop_spikes_m2=False),
                "window_pm8": dict(drop_spikes_m2=True, window=(-8000.0, 8000.0))}
    for v, kw in variants.items():
        spec = build("E21", "osnb", **kw)
        d = fit_spectrum(spec, [osnb("song")], "osnb", n_draws=a.draws, rng=rng, extra=osnb_extra)
        osn[v] = d
        out[f"OSNB {v}"] = dict(window_s=list(spec.window_s), y=spec.y.tolist(), B=spec.B.tolist(),
                                **summarize(d, osnb(), ["H2", "CO2", "M28"]))
    d = fit_spectrum(build("E21", "osnb", drop_spikes_m2=True), [osnb("cal05")], "osnb", n_draws=a.draws,
                     rng=rng, extra=osnb_extra)
    osn["cs_h2o_m2"] = d
    out["OSNB cs_h2o_m2"] = summarize(d, osnb(), ["H2", "CO2"])
    d = fit_spectrum(build("E21", "osnb", drop_spikes_m2=True), [osnb("song")], "osnb", n_draws=a.draws,
                     rng=rng, extra=osnb_extra, nominal=True)
    osn["fixed"] = d
    out["OSNB fixed-nuisance (stat only)"] = summarize(d, osnb(), ["H2", "CO2"])
    np.savez(ROOT / f"results/real_osnb{a.tag}.npz", **osn)

    # ---- CSN (all flybys): mixture of INMS and NIST libraries ----
    libs = [csn_inms(), csn_nist()]
    lib = libs[0]
    tg = ["H2", "CH4", "CO2", "NH3", "CO", "N2"] + MINORS
    csn = {}
    for fly in CSN:
        for v, kw in {"primary": {}, "pm30": dict(window=(-30000.0, 30000.0)), "inbound": dict(tsplit="in"),
                      "outbound": dict(tsplit="out"), "rule": dict(window="rule")}.items():
            try:
                spec = build(fly, "csn", **kw)
            except Exception as e:  # noqa: BLE001
                out[f"CSN {fly} {v}"] = {"error": str(e)}
                continue
            nd = a.draws if v == "primary" else a.draws // 2
            d = fit_spectrum(spec, libs, "csn", n_draws=nd, rng=rng)
            csn[f"{fly}_{v}"] = d
            rec = dict(window_s=list(spec.window_s), speed=spec.speed, ram=spec.ram_angle, **summarize(d, lib, tg))
            if v == "primary":
                t = thr["E21-csn" if fly == "E21" else "E14-csn"]
                rec["lrt"] = {sp: lrt_rows(spec, lib, lib.index(sp)) for sp in MINORS}
                rec["detected"] = {}
                for sp in MINORS:
                    q = np.percentile(d[:, lib.index(sp)], [2.5, 50])
                    rec["detected"][sp] = bool(rec["lrt"][sp] > t[sp] and q[0] > 0.1 * q[1])
                dfix = fit_spectrum(spec, [lib], "csn", n_draws=a.draws // 2, rng=rng, nominal=True)
                csn[f"{fly}_fixed"] = dfix
                rec["fixed_pattern"] = summarize(dfix, lib, ["H2", "CH4", "CO2", "NH3"])
            out[f"CSN {fly} {v}"] = rec
    np.savez(ROOT / f"results/real_csn{a.tag}.npz", **csn)
    (ROOT / f"results/real_summary{a.tag}.json").write_text(json.dumps(out, indent=1))
    print("done")


if __name__ == "__main__":
    main()
