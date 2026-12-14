"""R1 referee item 9: validate the ESD spike removal (A2) on synthetic Poisson m/z 2 series.
Uses the real E21 OSNB m/z 2 sample layout (f_t envelope, dt, counter) captured from build(),
draws Poisson counts at the fitted ratio, with and without injected spikes, and measures
(a) how many points ESD removes from clean data and the bias that removal adds to the ratio,
(b) how well it removes injected spikes."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import spectra
ROOT = Path(__file__).resolve().parents[1]
cap = {}
orig = spectra.esd_outliers
def spy(x, **k):
    cap["x"] = np.array(x); out = orig(x, **k); cap["out"] = out; return out
spectra.esd_outliers = spy
spectra.build("E21", "osnb", drop_spikes_m2=True)
x_real = cap["x"]; n = x_real.size
print("real E21 m/z2 samples", n, "ESD removed", len(cap["out"]))
# Scale model: x = counts/f_t, i.e. a counting series whose mean is the clean median.
# Reconstruct per-sample expected counts mu_k = q * f_k with q chosen so mean(x) matches the clean median;
# we use the real x's own median ratio and the empirical spread to set an effective count level.
med = np.median(x_real)
# effective counts per sample: Poisson var/mean^2 = 1/N  => N = (med/MAD_sd)^2
mad_sd = 1.4826 * np.median(np.abs(x_real - med))
Neff = max((med / mad_sd) ** 2, 1.0)
print("median ratio", med, "effective counts/sample", round(Neff, 1))
rng = np.random.default_rng(9)
res = {"n_samples": int(n), "real_removed": int(len(cap["out"])), "Neff": float(Neff), "trials": 2000}
def series(spikes):
    N = rng.poisson(Neff, n).astype(float)
    tag = np.zeros(n, bool)
    if spikes:
        j = rng.choice(n, spikes, replace=False); N[j] += rng.uniform(5, 30, spikes) * Neff; tag[j] = True
    return N / Neff * med, tag
for k in (0, 1, 3, 6):
    nrem, bias_keep, bias_drop, hit = [], [], [], []
    for _ in range(res["trials"]):
        x, tag = series(k)
        out = orig(x)
        keep = np.ones(n, bool); keep[out] = False
        nrem.append(len(out))
        bias_keep.append(np.log10(x.mean() / med)); bias_drop.append(np.log10(x[keep].mean() / med))
        if k: hit.append(tag[out].sum() / k)
    res[f"spikes{k}"] = {"mean_removed": float(np.mean(nrem)), "P_any_removed": float(np.mean(np.array(nrem) > 0)),
                         "bias_dex_kept": float(np.mean(bias_keep)), "bias_dex_after_ESD": float(np.mean(bias_drop)),
                         "spike_recall": float(np.mean(hit)) if k else None}
    print(k, res[f"spikes{k}"])
(ROOT / "results/esd_test.json").write_text(json.dumps(res, indent=1))
