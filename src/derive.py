"""E1 derived ratios, E2 (methanogenesis Gibbs energy), E3 (frozen) and E3b (post-hoc) from real fits.

Inputs: results/real_osnb.npz, results/real_csn.npz (src/fit_real.py), work/affholder_samples_std_*.npz.
Output: results/derived.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src_affholder"))
from energy import dG_from_plume  # noqa: E402
from inmslib import CSN_SPECIES  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
PCT = [2.5, 16, 50, 84, 97.5]
IO = {"H2O": 0, "H2": 1, "CO2": 2, "M28": 3}
IC = {s: k for k, s in enumerate(CSN_SPECIES)}
WATER = {"affholder_6.307e11": 6.307e11, "corrected_3.50e11": 6.307e11 / 1.80}  # "corrected" = 200 kg/s at 55.5 mol/kg; a water-rate reading, not a bug fix (v1.1)


def q(x):
    """Percentiles including +inf draws (R1 fix: no silent dropping); inf reported as None in JSON."""
    x = np.asarray(x, float)
    x = x[~np.isnan(x)]
    v = np.percentile(x, PCT)
    return [None if not np.isfinite(t) else float(t) for t in v]


def paired(a, b, rng, n):
    return a[rng.integers(0, len(a), n)], b[rng.integers(0, len(b), n)]


def main(n=20000, seed=7):
    rng = np.random.default_rng(seed)
    TAG = sys.argv[1] if len(sys.argv) > 1 else "_A6"
    O = np.load(ROOT / f"results/real_osnb{TAG}.npz")
    C = np.load(ROOT / f"results/real_csn{TAG}.npz")
    out = {}
    h2_os = O["primary"][:, IO["H2"]]
    co2_os = O["primary"][:, IO["CO2"]]

    def sel(a, libsel):  # A7: fit_real alternates libraries by draw index (even = INMS, odd = NIST)
        return a[0::2] if libsel == "inms" else a[1::2] if libsel == "nist" else a

    def ch4_source(key, libsel):
        if key in ("E21_inbound", "E21_outbound"):   # hang-up sensitivity (post-hoc, disclosed)
            return sel(C[key], libsel)
        if key == "E21":
            return sel(C["E21_primary"], libsel)
        return np.concatenate([sel(C[f"{f}_primary"], libsel) for f in ("E14", "E17", "E18")])

    combos = [(f"{lab}|{ls}", src, ls) for lab, src in (("primary_E21csn", "E21"), ("secondary_E14-18csn", "E14-18"))
              for ls in ("inms", "mix", "nist")]
    combos += [("sys_hangup_E21inbound|inms", "E21_inbound", "inms"), ("sys_hangup_E21outbound|inms", "E21_outbound", "inms")]
    for label, src, libsel in combos:
        csn = ch4_source(src, libsel)
        i = rng.integers(0, len(csn), n)
        j = rng.integers(0, len(h2_os), n)
        ch4, co2, nh3 = csn[i, IC["CH4"]], csn[i, IC["CO2"]], csn[i, IC["NH3"]]
        h2 = h2_os[j]
        R = ch4 / h2
        out[label] = {"CH4/H2O": q(ch4), "CO2/H2O": q(co2), "NH3/H2O": q(nh3), "H2/H2O (OSNB)": q(h2),
                      "CH4/H2": q(R), "H2:CH4": q(1 / R), "CO2/H2": q(co2 / h2), "CH4/CO2": q(ch4 / co2)}
        # ---- E2 ----
        # R1 referee fix, sign corrected in A9: keep zero-abundance draws at their mathematical limits.
        # dG = dG0 + RT ln[CH4 / (CO2 H2^4)]: H2 or CO2 -> 0 gives +inf (no energy); CH4 -> 0 gives -inf.
        ok = np.ones_like(h2, bool)
        with np.errstate(divide="ignore", invalid="ignore"):
            rh, rc = h2 / np.maximum(co2, 1e-300), ch4 / np.maximum(co2, 1e-300)
        bad = (h2 <= 0) | (co2 <= 0)                # -> +inf
        noch4 = (ch4 <= 0) & ~bad                    # -> -inf
        lim = np.where(bad, np.inf, -np.inf)
        bad = bad | noch4
        rh, rc = np.where(bad, 1.0, rh), np.where(bad, 1.0, rc)
        m = len(h2)
        pH = rng.uniform(8.5, 11.5, m)
        T = rng.uniform(273.0, 363.0, m)
        sysdcp = rng.uniform(-5, 5, m)  # neglected dCp systematic (energy.py)
        e2 = {}
        for mp in ("M1", "M2"):
            g = np.where(bad, lim, dG_from_plume(rh, rc, pH, T, mapping=mp) + sysdcp)
            g273 = np.where(bad, lim, dG_from_plume(rh, rc, pH, 273.15, mapping=mp) + sysdcp)
            res = {}
            for nm, gg in (("T273-363", g), ("T273", g273)):
                ub = float(np.percentile(gg, 97.5))
                p20 = float(np.mean(gg < -20))
                verdict = ("robust" if ub < -20 else "not robust" if p20 < 0.5 else "inconclusive")
                res[nm] = {"dG_q": q(gg), "P(dG<0)": float(np.mean(gg < 0)), "P(dG<-10)": float(np.mean(gg < -10)),
                           "P(dG<-20)": p20, "upper95": ub if np.isfinite(ub) else "inf", "verdict_frozen": verdict if mp == "M1" else "(systematic)"}
            for lo, hi in ((8.5, 9.5), (9.5, 10.5), (10.5, 11.5)):
                s = (pH >= lo) & (pH < hi)
                res[f"T273 pH{lo}-{hi}"] = q(np.where(bad[s], lim[s], dG_from_plume(rh[s], rc[s], pH[s], 273.15, mapping=mp)))
            e2[mp] = res
        out[label]["E2"] = e2
        # ---- E3 frozen: 99th pct of abiotic (Hbar+Hab pooled) CH4/H2 ----
        ab = np.load(ROOT / "work/affholder_samples_std_abiotic_all.npz")
        hb = np.load(ROOT / "work/affholder_samples_std_Hbar.npz")
        ha = np.load(ROOT / "work/affholder_samples_std_Hab.npz")
        e3 = {}
        for nm, d in (("pooled_frozen", ab), ("Hbar", hb), ("Hab", ha)):
            r_ab = 1.0 / d["H2_CH4"]
            up = float(np.percentile(r_ab, 99))
            p = float(np.mean(R[~np.isnan(R)] > up))   # R1 fix: inf (H2 = 0) counts as exceeding
            e3[nm] = {"abiotic_CH4/H2_p99": up, "P_exc": p,
                      "verdict": "survives" if p >= 0.95 else "does not survive" if p <= 0.5 else "inconclusive"}
        out[label]["E3"] = e3
        # ---- E3b: Affholder likelihoods with our posterior (post-hoc) ----
        try:
            from affholder_like import ModelKDE, posterior_likelihood, to_log_posterior
            bb = np.load(ROOT / "work/affholder_samples_std_B.npz")
            nH = len(hb["PhiH2"]); nHab = len(ha["PhiH2"]); N = nH + nHab
            e3b = {}
            for wl, wr in WATER.items():
                # R1 fix: keep zero draws at a floor of 1e-8 of H2O (below every model's support) instead of dropping
                FH2, FCH4 = np.maximum(h2, 1e-8) * wr, np.maximum(ch4, 1e-8) * wr
                post = to_log_posterior(FH2 / FCH4, FH2, FCH4)[rng.permutation(len(FH2))[:4000]]
                for pbh in (0.5, 0.05):
                    w = {"Hbar": nH / N, "Hab": nHab / N * (1 - pbh), "B": nHab / N * pbh}
                    L = {}
                    for nm, d in (("Hbar", hb), ("Hab", ha), ("B", bb)):
                        ls = to_log_posterior(d["H2_CH4"], d["PhiH2"], d["PhiCH4"])
                        k = ModelKDE(ls, weight=w[nm], max_n=5000)
                        L[nm] = {"joint_fluxes": posterior_likelihood(post, k, ("FH2", "FCH4"), joint=True),
                                 "ratio_only": posterior_likelihood(post, k, ("R1",), joint=True)}
                    tot = {v: sum(L[m][v] for m in L) for v in ("joint_fluxes", "ratio_only")}
                    e3b[f"{wl} P(B|H)={pbh}"] = {m: {v: (L[m][v] / tot[v] if tot[v] > 0 else None) for v in L[m]} for m in L}
            out[label]["E3b_posterior_model_probs"] = e3b
        except Exception as e:  # noqa: BLE001
            out[label]["E3b_error"] = repr(e)
    # degeneracy widening (fixed vs marginal), CSN
    wid = {}
    for f in ("E14", "E17", "E18", "E21"):
        if f"{f}_fixed" in C.files:
            wid[f] = {}
            for sp in ("H2", "CH4", "CO2", "NH3"):
                a = np.log10(np.maximum(sel(C[f"{f}_primary"], "inms")[:, IC[sp]], 1e-12))
                b = np.log10(np.maximum(C[f"{f}_fixed"][:, IC[sp]], 1e-12))
                wid[f][sp] = float(np.ptp(np.percentile(a, [2.5, 97.5])) / max(np.ptp(np.percentile(b, [2.5, 97.5])), 1e-9))
    # R = CH4/H2 (E21): marginal vs fixed-pattern/fixed-nuisance
    e21 = sel(C["E21_primary"], "inms")
    rm = e21[:, IC["CH4"]][rng.integers(0, len(e21), n)] / h2_os[rng.integers(0, len(h2_os), n)]
    rf = C["E21_fixed"][:, IC["CH4"]][rng.integers(0, len(C["E21_fixed"]), n)] / O["fixed"][:, IO["H2"]][rng.integers(0, len(O["fixed"]), n)]
    lw = lambda x: float(np.ptp(np.percentile(np.log10(x[np.isfinite(x) & (x > 0)]), [2.5, 97.5])))
    wid["R_E21"] = {"marginal_95_dex": lw(rm), "fixed_95_dex": lw(rf), "ratio": lw(rm) / lw(rf)}
    out["width_ratio_marginal_over_fixed_95"] = wid
    (ROOT / f"results/derived{TAG}.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1)[:6000])


if __name__ == "__main__":
    main()
