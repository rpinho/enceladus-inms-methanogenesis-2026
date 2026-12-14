# Affholder et al. 2021 reproduction: abiotic, habitable and biotic predictions

Paper: Affholder, Guyot, Sauterey, Ferrière, Mazevet, Nat. Astron. 5:805 (2021), doi:10.1038/s41550-021-01372-6.
Author Correction to equation 17: Nat. Astron. 8:1066 (2024).
Code: https://gitlab.com/antonin.affholder/enceladus_bayesian_methanogenesis, cloned 2026-12-13 into `data/raw/affholder_repo/` (gitignored).
**Commit `337953ce4322a7d2201eee74dcc72c5776fe3a65`** (2022-06-27, "Minor corrections on the README"). That is HEAD. The model code dates from 2021-05-04.

## 1. What the code does

**Simulator** (`pyEnceladus/simulation_qstar.sim_meth_enc`, called by `biosims.runOneBatch`): one hotspot of fixed power **F = 5e9 W**. Ocean temperature To = 275 K, mixing layer ε = 1 m, radial grid 0–100 m (dr = 0.1 m), g = 0.12. Gaussian hydrothermal flux density: jf(r) = Jmax·exp(−r²/c²), with c fixed by energy conservation, F = Cp(Tf−To)·∫jf. Local steady temperature T(r), and buoyant convective flux jc(r) (Goodman 2004).
- **Abiotic composition** (`physical.abiotic_conc`): c(r) = (jf/jc)(c_f − c_o) + c_o for H2, CO2 and CH4. Plume flux Φ_X = Σ jc·c·2πr·dr. In closed form, **Φ_X,ab = Q_f·(X_f − X_o) + Q_c·X_o**, where Q_f = ∫jf ≈ F/(Cp(Tf−To)) and Q_c = ∫jc (`totF`). There is no serpentinization chemistry: [CH4]_f and [H2]_f are drawn independently from log-uniform priors. "Abiotic CH4" means CH4 that is already in the vent fluid.
- **Biotic composition** (`universal_htv.RunBioHTV_Qstar`): at each r, hydrogenotrophic methanogens (CO2 + 4H2 → CH4 + 2H2O) take the medium to the steady-state reaction quotient Q* = exp(−[ΔG0 + (d + e_m/ΔG_diss)·ΔG_diss/q_cat]/RT), with d = 0.03 d⁻¹ and τ = 1.73e-5. Composition is solved by brentq, and only where Q0 < Q*.
- **Model labels** (`data_setup_script.tablegen`): "uninhabitable" H̄ is the case where biology leaves the composition unchanged (`H2 == H2_ab`). Otherwise the case is "habitable". With probability P(B|H), and if totB > the minimal positive biomass, a habitable case becomes "inhabited" B and reports the biotic composition. Habitable cases that are not inhabited (H_ab) report the abiotic composition.
- **Observables:** ΦH2 = H2 flux × s/yr, ΦCH4 likewise, and H2:CH4 = ΦH2/ΦCH4. So **log R1 = log ΦH2 − log ΦCH4 exactly**: only two of the three observables are independent.
- **Likelihood** (`likelihoods.py`, notebooks `poolABC`/`highermethane`; this is ED Fig. 5): for each model and each observable separately, a 1-D Scott Gaussian KDE of the log10 simulated values, integrated over the log10 observation box and multiplied by the model's fraction of the 40,000-row reference table. The paper never forms a joint likelihood. Model choice in the paper uses ABC random forests (sklearn) on the same three statistics.

**Priors on θ** (log-uniform, mol/kg; `data/standard_priors.csv`, `data/moremethane_priors.csv`, verified against the 50k-row prior tables):

| param | standard | "higher methane" |
|---|---|---|
| [H2]_f | 1e-8 – 1e-1 | same |
| [H2]_o | 1e-8 – 1e-6 | same |
| [CO2]_f | 1e-8 – 1e-6 | same |
| [CO2]_o | 4e-3 – 1e-1 | same |
| **[CH4]_f** | **1e-8 – 1e-4** | **1e-8 – 1e-1** |
| [CH4]_o | 1e-8 – 1e-6 | same |
| Tf (K, uniform) | 300 – 620 | same |

**Observation box** (`data/observations/observations.csv`): H2:CH4 = 1.333–14; ΦH2 = 2.52e9–8.83e9 mol/yr; ΦCH4 = 6.31e8–1.89e9 mol/yr. In `data_setup_script.py` these are built as `mol% × 200 kg/s × s/yr`. Mol% times kg/s gives mol/s at 100 mol/kg. With water at 55.5 mol/kg the box corresponds to a water rate of about 360 kg/s rather than the 200 kg/s in the code comment. Published plume water rates span roughly 200 to 1,000 kg/s, so this may be an intended choice; we could not tell from the code alone and do not call it an error. We show the flux comparison for both readings (their box, and the box ×1/1.80 for 200 kg/s at 55.5 mol/kg). The ratio bounds are unaffected.

**Eq. 17 (Author Correction).** `universal_htv.Dgdiss` computes `200 + 18*(6-NoC)**1.8 + exp(((( -0.2-gamma)**2)**0.16)*(3.6+0.4*NoC))` kJ/C-mol × 1000. The **0.16 exponent is present**, so the code has the corrected form (Kleerebezem & van Loosdrecht 2010). The erratum fixed a typesetting error and the published runs are unaffected. With NoC = 1 and γ = 4 (from `data_htv.methanogens`, the dict the simulator uses), ΔG_diss ≈ 1.09e6 J/C-mol. The uncorrected form would give exp(70.6). Minor unrelated slip: `data_htv.BioRunMeth['gamma'] = NoC` (=1). The simulator uses only `tau` from BioRunMeth, so this has no effect. Another dead-code bug: `biosims.makeOnePrior` returns `'CH4f': CO2o`, but it is unused, since `makePriors` is used.

## 2. What we ran

Environment: lane venv, Python 3.14.9, numpy 2.5.5, scipy 1.18.1, pandas 3.1.2. **No packages installed.** sklearn, pyabc, seaborn and tqdm were not needed. We called their model functions directly instead of running `batch_runs.py`, `data_setup_script.py` or the notebooks, which need those packages.

- `src_affholder/run_sims.py`: drives `smqs.sim_meth_enc` row by row exactly as `runOneBatch` does (F = 5e9, To = 275, dth = 0.03, `**dhtv.methanogens, **smqs.defsimpar`, float32 storage), with chunked CSV output. **The only shim is `np.product = np.prod`** (removed in numpy 2). Model code is unchanged.
  - **Re-simulation of their published prior rows** (rows 0–4999 of each scenario, 10,000 sims).
  - **Fresh simulations under their default priors** with new seeds: 10,000 standard (seed 20261213) and 10,000 higher-methane (seed 20261214). The draws use the same scheme as `makePriors`.
  - `src_affholder/run_all_sims.sh` runs all of this as one process at a time, at ~160 MB RSS. The whole 30,000-sim batch took 54.9 min wall (266 s CPU) on the loaded machine (load average ~200); their log shows 43 min for 50k.
- `src_affholder/analyze.py`: builds the samples, percentiles and likelihood reproduction from their published 50,000-row raw outputs (`data/*/000/core_batch_000raw.csv`), which the bit-exact rerun validates, plus our fresh runs. Their pickled `.npy` reference tables are read with a numpy-only restricted unpickler; their pickled seed files were not loaded. Wall time ~7.5 min, 168 MB peak.
- `src_affholder/affholder_like.py`: the reusable module, described in §5.

Outputs: `work/affholder_samples_{std,hm}_{Hbar,Hab,abiotic_all,B}.npz`, with keys PhiH2, PhiCH4, H2_CH4 and the θ draws `theta_*` for each sample. Also `data/affholder_summary.csv` (percentiles) and `data/affholder_likelihood_repro.csv`.

## 3. Reproduction checks

**a. Simulator.** Re-simulated rows match their published raw table **bit-exactly in all 8 output columns** (std 5000/5000 rows; higher-methane 5000/5000 rows). All brentq solves converged.

**b. Likelihoods (ED Fig. 5 quantity), from their own reference tables, vs the bar labels in their notebook figures.** The notebook labels: values < 0.001 print "≈0" and values < 0.01 print "<1%". The ED Fig. 5 caption labels values below 1e-4 "≈0". We did not see the paper figure itself, since it is paywalled.

| scenario, P(B|H) | model | ΦH2 ours / nb | ΦCH4 ours / nb | H2:CH4 ours / nb |
|---|---|---|---|---|
| standard, 0.5 | H̄ | 0.0038 / <1% | 1e-12 / ≈0 | **0.175 / 0.18** |
| | H_ab | 0.037 / 0.04 | 8e-13 / ≈0 | 3.0e-4 / ≈0 |
| | B | 0.038 / 0.04 | 0.0129 / 0.01 | 0.0217 / 0.02 |
| standard, 0.05 | H̄ | 0.0038 / <1% | 1e-12 / ≈0 | 0.175 / 0.18 |
| | H_ab | 0.070 / 0.07 | 4e-15 / ≈0 | 5.9e-4 / ≈0 |
| | B | 0.0039 / <1% | 0.0012 / <1% | 0.0022 / <1% |
| higher CH4, 0.5 | H̄ | 0.0053 / <1% | **0.0548 / 0.06** | 0.117 / 0.12 |
| | H_ab | 0.035 / 0.04 | 0.0069 / <1% | 0.018 / 0.02 |
| | B | 0.038 / 0.04 | 0.0156 / 0.02 | 0.034 / 0.03 |
| higher CH4, 0.05 | H̄ | 0.0053 / ≈0 ✗ | 0.0548 / 0.02 ✗ | 0.117 / <1% ✗ |
| | H_ab | 0.069 / 0.07 | 0.013 / 0.04 ✗ | 0.033 / 0.14 ✗ |
| | B | 0.0034 / <1% | 0.0017 / <1% | 0.0036 / 0.01 ✗ |

- Standard, both priors: **all 18 values match** at the notebook's display precision.
- Higher-methane, P = 0.5: 8 of 9 match. ΦCH4 for H̄ gives 0.0548, displayed 0.05, vs 0.06 in the notebook.
- Higher-methane, P = 0.05: the notebook output does not match the repo's `reftable_*_005.npy`. Its own H̄ bars are also not reproducible from any relabelling, because H̄ membership and H̄ samples cannot depend on P(B|H): both of their tables and our relabels give the identical 0.0053/0.0548/0.117. The notebook notes that higher-methane files "were regenerated". We conclude the stored figure output is stale relative to the shipped data. Which version the paper's panel d shows is UNVERIFIED.
- Relabelling their raw sims ourselves (`tablegen_labels`, seed 12345) changes H_ab and B by ≤ 3% relative to their tables at P = 0.5. Example: ΦCH4|B 0.0127 vs 0.0129. This is only the random habitable→inhabited draw.
- The swap-in function (§5), fed 20,000 uniform draws in the box and multiplied by box width, reproduces the quad-integrated numbers to ≤ 1% (e.g. 0.17511 vs 0.17517). Those rows are `swapin_uniform_marg_*` in the CSV.

**c. Not reproduced:** the ABC-RF posterior probabilities (sklearn not installed; RF needs `random_state` plus the bootstrap tables). The notebook outputs give P(B|x0) = 1.0 for the standard set and 0.61 (mean over 10 bootstraps 0.59) for higher methane at P(B|H) = 0.5. The "P(B|H) > ~0.35" threshold from press summaries is still UNVERIFIED.

## 4. Abiotic predictions (their default priors, 50,000 published sims)

CH4/H2 = 1/(H2:CH4). Observed box: CH4/H2 = 0.0714–0.75; ΦCH4 = 6.3e8–1.9e9 mol/yr. Full table (also ΦH2, and the fresh-seed rows): `data/affholder_summary.csv`.

| scenario | model | n | CH4/H2 p1 / p5 / p16 / p50 / p84 / p95 / p99 / max | frac CH4/H2 ≥ 1/14 | ΦCH4 p50 / p95 / p99 / max (mol/yr) | frac ΦCH4 in box |
|---|---|---|---|---|---|---|
| std | H̄ | 33,983 | 4.8e-4 / 2.8e-3 / 0.018 / 0.51 / 13.9 / 88 / 443 / 2650 | 0.72 | 4.9e5 / 1.9e7 / 4.8e7 / **1.4e8** | 0 |
| std | H_ab | 16,017 | 1.5e-6 / 5e-6 / 2.1e-5 / 2.7e-4 / 2.9e-3 / 0.012 / 0.035 / **0.128** | 0.0008 | 3.3e5 / 1.4e7 / 3.3e7 / 9.3e7 | 0 |
| std | all abiotic | 50,000 | 3.2e-6 / 2.0e-5 / 2.5e-4 / 0.059 / 5.5 / 52 / 317 / 2650 | 0.49 | 4.3e5 / 1.7e7 / 4.3e7 / 1.4e8 | 0 |
| std | B | 16,016 | 2.1e-4 / 9e-4 / 3.7e-3 / 0.020 / 0.062 / 0.126 / 0.216 / 0.334 | 0.13 | 3.3e7 / 1.1e9 / 2.7e9 / 5.3e9 | 0.082 |
| hm | H̄ | 36,642 | 8.5e-4 / 6.6e-3 / 0.085 / 7.3 / 1840 / 3.5e4 / 2.6e5 / 2.6e6 | 0.85 | 1.6e7 / 1.2e10 / 3.8e10 / 1.4e11 | 0.076 |
| hm | H_ab | 13,358 | 1.8e-6 / 7.7e-6 / 4.3e-5 / 1.3e-3 / 0.16 / 1.45 / 5.4 / 21 | 0.21 | 1.7e6 / 6.2e9 / 2.0e10 / 6.6e10 | 0.050 |
| hm | all abiotic | 50,000 | 5.6e-6 / 5.7e-5 / 2.1e-3 / 1.06 / 528 / 1.9e4 / 1.9e5 / 2.6e6 | 0.68 | 8.4e6 / 1.1e10 / 3.3e10 / 1.4e11 | 0.069 |
| hm | B | 13,357 | 2.8e-4 / 1.3e-3 / 6.9e-3 / 0.037 / 0.24 / 1.66 / 5.8 / 21 | 0.34 | 1.2e8 / 6.6e9 / 2.1e10 / 6.7e10 | 0.118 |

Fraction of samples with all three observables inside the box: std H̄ 0, H_ab 0, B 0.025; hm H̄ 5e-4, H_ab 0.019, B 0.043.

**Fresh-seed check** (10,000 new sims per scenario, our seeds): the same picture within sampling noise. Standard: H̄ CH4/H2 p50 0.50, 71% ≥ 1/14; H_ab max 0.13 (0.09% ≥ 1/14); max abiotic ΦCH4 1.28e8 mol/yr (0 in box); B CH4/H2 p50 0.020, 13% ≥ 1/14. Higher CH4: H̄ 85% ≥ 1/14; abiotic ΦCH4 in box 6.8%; B 34% ≥ 1/14.

**What this means for our test (CH4 relative to H2):**
1. **In Affholder's model the abiotic H2:CH4 ratio does not exclude abiotic origin.** In the standard run, 72% of uninhabitable (H̄) samples have CH4/H2 above the observed lower edge. H̄ has the *highest* H2:CH4 likelihood of the three models (0.175 vs 0.02 for B). The rejection of abiotic models in the standard run comes **entirely from ΦCH4**. The abiotic CH4 flux is capped at Q_f·[CH4]_f,max ≈ 4.8e4 kg/s × 1e-4 mol/kg ≈ 1.4e8 mol/yr, below the 6.3e8 lower bound. That cap is set by the prior upper bound [CH4]_f ≤ 1e-4 mol/kg and the fixed 5 GW hotspot (with Tf ≥ 300 K).
2. Their abiotic CH4/H2 has no serpentinization physics. It is the ratio of independent log-uniform draws, and high-CH4/H2 abiotic cases are the ones with very low [H2]_f (median 10^-6.3 mol/kg). So it gives **no ceiling on abiotic CH4/H2**: p99 = 443, max 2650 (standard). Any "exceeds abiotic" claim based on the ratio needs a different abiotic model, for example equilibrium or kinetic H2–CH4 coupling (Ménez-type, McCollom).
3. The **habitable-but-uninhabited** case (H_ab) is the one with a tight ratio ceiling: CH4/H2 ≤ 0.128 (max), p99 = 0.035. Only 0.08% of samples are ≥ 1/14. This is a selection effect of the habitability criterion (high H2 is needed for methanogens to have energy). The ceiling vanishes once [CH4]_f is allowed up to 0.1 mol/kg (hm H_ab max 21).
4. Even the biotic model B rarely reaches the observed ratio: CH4/H2 p50 = 0.020, and 13% ≥ 1/14 (standard).

## 5. Swap-in likelihood (`src_affholder/affholder_like.py`)

- `ModelKDE(logsamples, weight)` builds Scott Gaussian KDEs of one model's log10 [ΦH2, ΦCH4, R1]. The joint KDE is 2-D on (ΦH2, ΦCH4), because R1 is exactly their ratio and a 3-D KDE is singular. `weight` = P(model) in the reference table, i.e. their "scale".
- `posterior_likelihood(post_log, kde, variables=('FH2','FCH4'), joint=True, log_prior_density=None)` returns weight × mean_k p_model(x_k)/π(x_k) over posterior draws x_k (log10 space). If the draws come from q ∝ L·π, this equals P(data|model) up to a constant shared by all models, so model ratios are exact. With a log-flat π (default) it is the plain mean density.
  - `variables=('R1',)` gives the ratio-only test.
  - `joint=False` returns a per-variable dict (their presentation).
  - More than 2 joint variables raises an error.
  - Their box number = box width × this quantity over uniform-box draws (`uniform_box_draws`, `box_volume`).
- `to_log_posterior(R1, FH2, FCH4)` converts linear draws.
- Also provided: `tablegen_labels` (their labelling, same RNG stream), `published_style_likelihoods` (their ED Fig. 5 quantity), `safe_load_npy`.
- Example, joint 2-D box likelihood (not in the paper), standard P(B|H) = 0.5: H̄ 1.1e-8, H_ab 2.3e-11, B 4.0e-3. Higher CH4: 5.8e-4, 2.4e-3, 5.8e-3.
- Caveat: if our posterior for ΦH2 and ΦCH4 uses a different water-rate convention than their box, the ×1.80 water-rate factor above shifts the flux comparison. The ratio is unaffected.

## 6. Deviations and assumptions

1. numpy 2 shim `np.product = np.prod`. scipy ≥ 1.16 `quad` needs a scalar integrand, so we use `Lfun(x)[0]`. Both are numerically neutral, as the bit-exact rerun and the matching likelihoods show.
2. We did not run `batch_runs.py`, `data_setup_script.py`, the notebooks or `likelihoods.py` themselves: they import sklearn, pyabc and seaborn, which are absent, and use `np.float`/`np.int`, which numpy 2 removed. We call their model functions and reimplemented the labelling and likelihood code verbatim (vectorised `tablegen` labelling, same RNG stream).
3. Percentiles use their published 50k raw outputs, validated by the bit-exact rerun, rather than only our 10k fresh runs. The fresh runs are reported alongside.
4. In the per-model sample files, B = all habitable sims with totB > min positive biomass (biotic composition) and H_ab = all habitable sims (abiotic composition), with no random P(B|H) thinning. Thinning only rescales the likelihood weight, not the distributions.
5. Not loaded (pickle, untrusted): `*seed.pck`, `bootstrap_*.npy`. The `reftable_data_*.npy` dicts were loaded with a whitelist unpickler (numpy reconstruct globals only).
6. Committed `__pycache__/*.pyc` (cpython-37/39) in the repo are inert under Python 3.14; we set `sys.dont_write_bytecode`.
7. Paper main text and figures are paywalled and not read. "Published" values above are the repo notebooks' stored figure outputs, not the journal figure.
