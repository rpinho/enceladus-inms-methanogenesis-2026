# indep/: independent MCMC fitter for INMS neutral spectra (implementation B)

This is the second of two independent E1 fitters required by FREEZE.md ("Swarm / independence").
It was written only from FREEZE.md "Method (E1)" and a short task brief. No file in `src/`
or `tests/` was opened, and no INMS count data (`data/raw/inms/`) was read.

Files:
- `fit_mcmc.py`: forward model, `fit()`, `fit_rows()`, `simulate()`, `simulate_rows()`
- `test_fit_mcmc.py`: unit tests (`.venv/bin/python -m pytest indep -q`; 15 pass, about 25 s)
- `run_coverage.py`: coverage study (one process, writes one JSON line per spectrum, resumable)
- `summarise_coverage.py`: coverage table from that JSONL
- `run_rows_check.py`: noisy synthetic check of `fit_rows` (duplicate channels, INMS sens, ram factors)

## Model

Expected counts at integer m/z channel m:

    lambda(m) = B(m) + T(m) * sum_i c_i P_i(m),   T(m) = exp(slope * ln(m/18)),
    c_i = A * n_i * sigma_i * s_i,   n_H2O = 1

The likelihood is Poisson in raw counts.

| parameter | prior |
|---|---|
| log10 n_i (every library species except H2O) | uniform on [-7, 0] (log-uniform on [1e-7, 1]) |
| log10 A | flat, on ±10 dex around a data-based estimate (A is only a scale) |
| slope | N(0, 0.1) |
| ln s_i (every species, H2O included) | N(0, 0.2); marginalised exactly, see "Sensitivity reparametrisation" |
| pattern multiplier, every non-base peak with rel ≥ 0.01 of base | log-normal, sigma_ln 0.25 (0.15 for H2O and CO2, 0.5 for H2O m/z 2), sampled standardised. Each pattern is renormalised to unit sum after perturbation |
| log10 k_wall (option `wall=True`) | uniform on [-4, -1]; the effective H2 density is n_H2 + k_wall n_H2O |

Peaks below 1% of base stay fixed. A peak that falls outside the fitted channels still
counts in the normalisation (those ions are lost), but it is not observed.

**Library note.** `data/fragpatterns_nist.csv` has no m/z 1 or 2 peak for H2O. So the
sigma 0.5 H2O m/z 2 nuisance exists in the code but is inactive with this file. Any H2+
from water dissociation is therefore not modelled. This matters for real H2, and it must
be compared with implementation A and with the INMS-measured patterns
(`data/fragpatterns_inms.csv`, not used here).

## Inputs

- **Patterns:** `data/fragpatterns_nist.csv`, grouped by integer m/z and normalised to base = 1.
- **Cross sections:** `data/ionization_xsec.csv`, column `sigma_total_1e-16cm2` (Å², 70 eV rows).
  The file lists some species more than once (H2O three times; CO2, N2 and C3H6 twice).
  **Rule chosen here:** take the row whose `method` contains "experiment" (the Lindsay &
  Mangan recommended values: H2O 1.99, CO2 3.27, N2 2.30), otherwise the first listed row
  (NIST BEB). This choice is mine and is not in FREEZE.md. It shifts H2O-relative ratios by
  up to about 0.06 dex, inside the sigma_ln 0.2 sensitivity prior. Reconcile it with
  implementation A.
- **Fallback:** for a species missing from the CSV (currently only PH3), the code uses a
  labelled `FALLBACK_XSEC_A2` dict. Its values are approximate literature values with the
  source cited per entry, and they were **not** re-checked against those sources. Each
  fit returns `diagnostics['xsec_sources']`.

## Fitting procedure

1. **Fixed-nuisance Poisson MLE.** With every nuisance at nominal, the model is linear in
   c_i, so a non-negative Poisson regression is solved by EM. A damped-Newton
   (Levenberg-Marquardt) step then polishes it in (log10 n, log10 A) space.
2. **Full MAP.** Damped Newton over all sampled parameters, with batched finite-difference
   gradient and Hessian. L-BFGS-B was tried first and failed: its first Cauchy step jumps
   to the box bounds, because curvature differs by about 10^6 between log A and the minor
   species.
3. **Sensitivity reparametrisation** (`sens_mode="analytic"`, the default). The data see
   s_i only through m_i = log10 n_i + e_i - e_H2O (e = log10 s) and through A*s_H2O. That
   is an exact degeneracy, and emcee mixed very slowly along it. The sampler therefore runs
   on m_i, and e ~ N(0, 0.2/ln10) is drawn from its prior afterwards:
   log10 n_i = m_i - e_i + e_H2O. This is exact except that the [1e-7, 1] box is applied
   to m_i rather than n_i, which matters only within a few tenths of a dex of the box edges
   (the lower tail of upper-limit species). `sens_mode="sampled"` keeps the direct version.
4. **Walker initialisation.** Walkers start from the Laplace approximation at the MAP,
   inflated by 1.5, with at most about 1 dex of spread per abundance, reflected into the
   box. 2·ndim+2 walkers (154 for the 15-species NIST library, ndim = 76).
5. **Sampling.** emcee 3.1.6 `DEMove` only, vectorised log-probability, 12000 steps,
   chain thinned by 25, first 40% discarded as burn-in. About 0.2 GB peak footprint and
   about 1.5 min per fit on the (heavily loaded) Mini. Parallel tempering was not needed.
6. **Diagnostics returned:** mean acceptance, integrated autocorrelation time per parameter
   (emcee `integrated_time`, tol = 0, rescaled for thinning), and post-burn steps / tau_max.

### Sampler problems found and fixed (they would have hit the other implementation too)

- **The emcee `DESnookerMove` is biased here.** A 0.8 DEMove + 0.2 DESnookerMove mixture,
  run on a plain 76-d standard normal (154 walkers, 8000 steps), gives a per-coordinate
  sd of **0.82** from both a narrow and a wide start. DEMove alone and StretchMove both
  give 1.00. My first coverage run used that mixture, and its posteriors were too narrow:
  - prior-only directions (u_sens) had sd 0.81 instead of 1;
  - the CO2/H2O sd was 0.10 dex, while the sensitivity degeneracy alone forces it to be
    at least √2·0.2/ln10 = 0.123 dex;
  - coverage was pooled 68% → 0.54 and pooled 95% → 0.84 over 32 spectra
    (`work/indep/coverage_v1_DEmoves_underdispersed.jsonl`).
  With the final settings, CO2 sd is 0.126 dex and the mean u_pat sd agrees between
  DEMove and StretchMove (0.917 against 0.916).
- **Cross-section units.** Column `sigma_total_1e-16cm2` was at first read as cm² and
  multiplied by 1e16. A unit test now guards this, and the amplitude box is centred on
  the data so that a scale error can no longer pin the sampler at a wall.

## API

```python
from fit_mcmc import fit, fit_rows, simulate, simulate_rows

# one value per channel
r = fit(y, channels, B, species, patterns_csv, xsec_csv=None, wall=False, **options)

# real-data form: rows (a channel may repeat, e.g. one row per detector counter)
#   lambda_row = B_row + expo_row * T(ch_row) * sum_i c_i P_i(ch_row)
r = fit_rows(ch, y, B, expo, species, patterns_csv=None, xsec_csv=None, sens_csv=None,
             F=None, wall=False, nsteps=12000, nwalkers=None, burn_frac=0.4, seed=0,
             thin=25, vary_patterns=True, vary_sens=True, vary_slope=True,
             sens_mode="analytic")
#   sens_csv: e.g. data/fragpatterns_inms_pds.csv (species, mz, rel_intensity, sens).
#             Then sigma_i = sens_i * sum(rel_intensity_i), and the patterns come from
#             that same file (patterns_csv is ignored).  Every library species must be
#             in it: that file has no O2, H2S, CH3OH or H2CO.
#   F:        {species: ram factor}, c_i = A n_i sigma_i s_i F_i, so the reported
#             n_i/n_H2O = (c_i/(sigma_i s_i F_i)) / (c_H2O/(sigma_H2O s_H2O F_H2O)).
#             Missing species default to 1.

r["samples"][sp]        # posterior draws of log10(n_sp / n_H2O), every library species
r["derived"]            # 'CH4/H2', 'CO2/H2', 'CH4/CO2' (log10), when the species are present
r["summary"][key]       # median, lo68, hi68, lo95, hi95
r["kwall"]              # log10 k_wall draws, only if wall=True
r["mle"], r["map"]      # fixed-nuisance MLE (log10 n) and full MAP (all parameters)
r["diagnostics"]        # acceptance, tau, tau_max, steps_over_tau, runtime_s, xsec_sources, ...

y, B, truth = simulate(composition, channels, species, patterns_csv, xsec_csv=None,
                       peak18=1e6, bkg=5.0, rng=None, perturb=True, kwall=None, noise=True)
y, B, truth = simulate_rows(composition, ch, expo, species, patterns_csv=None,
                            xsec_csv=None, sens_csv=None, F=None, peak18=1e6, bkg=5.0,
                            rng=None, perturb=True, kwall=None, noise=True)
```

**H2O → m/z 2.** FREEZE names the sigma 0.5 H2O→H2+ nuisance explicitly, so that peak is
perturbed whenever it is present, even below the 1% threshold. That is the case in the PDS
file, where it is 0.94% of base. The NIST file has no such peak.

Use `vary_patterns=vary_sens=vary_slope=False` to get the frozen "fixed-pattern fit".

`simulate` is this implementation's own generator. With `perturb=True` it draws the slope,
the sensitivities and every pattern multiplier from the fitter's priors. It then sets A so
that the noiseless m/z 18 signal equals `peak18`. A species missing from `composition` is
absent (n = 0).

## Validation results

All runs are single-process, about 0.2 GB footprint, on the shared Mini (load average
about 230 on 18 cores, so wall times are pessimistic). Raw results are in `work/indep/`.

### 1. Noiseless recovery (`work/indep/noiseless.log`)

Setup: the 15-species NIST library; truth H2 5e-3, CH4 2e-3, CO2 6e-3, NH3 8e-3,
HCN 3e-4, CO 1e-3, CH3OH 1e-4; nominal patterns; peak at m/z 18 = 1e6 counts;
B = 5 per channel.

- **MLE:** the fixed-nuisance MLE returns every true log10 ratio to within 0.001 dex.
- **Fixed-nuisance posterior:** medians are within 0.01 dex of the truth.
- **Full-nuisance posterior:** medians are within 0.03 dex of the truth, and every truth
  lies inside its 68% interval. Typical 95% width is 0.4–0.5 dex, set mainly by the
  sensitivity prior.
- **Unit test:** `test_noiseless_recovery_fixed_nuisance` checks this.

(This log was produced before the final sampler change. The noiseless MLE path is
unchanged.)

### 2. Coverage over 32 noisy synthetic spectra (`work/indep/coverage.jsonl`)

**Generator** (`simulate`, which is not the fitter's nominal model):
- H2O = 1;
- H2, CH4, CO2 and NH3 each log-uniform in 3e-4..2e-2;
- 3 of {HCN, C2H2, CO, N2, H2S, CH3OH}, each log-uniform in 1e-5..3e-3;
- slope, per-species sensitivities and every pattern multiplier drawn from the priors;
- m/z 18 peak 1e6 counts, B = 5 per channel, channels 1–99, Poisson noise.

**Fit settings:** library = the 15 species H2O, H2, CH4, CO2, NH3, CO, N2, HCN, C2H2,
C2H4, H2S, CH3OH, C2H6, H2CO, O2 (all present in the CSV); default `fit` settings
(12000 steps, 154 walkers, ndim 76).

| quantity (log10, rel. H2O) | 68% coverage | 95% coverage | median bias | median abs. bias | median 95% width |
|---|---|---|---|---|---|
| H2     | 0.66 | 0.94 | +0.006 | 0.101 | 0.55 |
| CH4    | 0.69 | 0.97 | -0.027 | 0.106 | 0.51 |
| CO2    | 0.69 | 1.00 | +0.002 | 0.084 | 0.49 |
| NH3    | 0.56 | 0.94 | -0.117 | 0.175 | 0.89 |
| CH4/H2 | 0.66 | 0.94 | -0.033 | 0.104 | 0.56 |
| pooled (160 intervals) | **0.65** | **0.96** | | | |

**Restricted to truth ≥ 1e-3:**

| species | n | 68% coverage | 95% coverage | median abs. bias (dex) |
|---|---|---|---|---|
| H2  | 18 | 0.72 | 0.94 | 0.095 |
| CH4 | 24 | 0.75 | 0.96 | 0.094 |
| CO2 | 22 | 0.77 | 1.00 | 0.067 |
| NH3 | 20 | 0.75 | 0.95 | 0.131 |

**Notes on the coverage results:**
- The binomial standard error with n = 32 is about 0.08 at 68% and 0.04 at 95%.
- The five quantities in one spectrum share e_H2O, so they are correlated.
- **NH3** is the weakest. It sits under the H2O m/z 17 peak, whose sigma_ln is 0.15. Below
  about 1e-3 the NH3 posterior drops to the log-uniform prior, which extends down to 1e-7,
  while the truths were drawn only down to 3e-4. That mismatch between prior and generator
  range is what pulls NH3 68% coverage down to 0.56.
- **Note for C1:** FREEZE C1 asks for a median absolute bias in log10 below 0.1 for
  species ≥ 1e-3. The sensitivity prior alone gives each H2O-relative ratio an irreducible
  sd of 0.123 dex, i.e. an expected median absolute error of about 0.083 dex. So C1's 0.1
  threshold sits close to that floor. NH3 at 0.131 fails it over 20 spectra; H2, CH4 and
  CO2 pass. This is worth a look before C1 is run at 500 spectra.

**Diagnostics:**
- acceptance: median 0.11, range 0.05–0.17;
- tau_max: median 509 steps, range 306–684;
- post-burn steps / tau_max: median 14, minimum 10.5 (emcee's guide asks for 50, so tau
  estimates are approximate);
- runtime: median 80 s per fit, 43 min in total.

**Earlier runs, kept for the record:**
- `coverage_INVALID_xsec_unit_bug.jsonl` (14 spectra): the cross-section unit bug.
- `coverage_v1_DEmoves_underdispersed.jsonl` (32 spectra): the biased DE-snooker mixture.
  Pooled coverage 0.54 / 0.84.

### 3. `fit_rows` check (`work/indep/rows.jsonl`, 12 spectra)

**Setup:**
- channels 1–99, each appearing twice (exposure 1.0 and 0.05);
- INMS PDS patterns and sensitivities (`sens_csv`);
- ram factors F = {H2: 1.4, CH4: 1.2, CO2: 0.9, NH3: 1.1};
- library H2O, H2, CH4, CO2, NH3, CO, N2, HCN, C2H2, C2H4, C2H6 (the PDS file has no
  O2, H2S, CH3OH or H2CO);
- otherwise the same generator.

**Noiseless:** the unit test recovers the MLE to within 0.002 dex, with F applied and
duplicate rows.

**Noisy results:**

| quantity | 68% coverage | 95% coverage | median abs. bias (dex) |
|---|---|---|---|
| H2     | 0.33 | 0.58 | 0.36 |
| CH4    | 0.50 | 1.00 | 0.12 |
| CO2    | 0.42 | 0.92 | 0.16 |
| NH3    | 0.50 | 0.83 | 0.58 |
| CH4/H2 | 0.42 | 0.50 | 0.42 |
| pooled | 0.43 | 0.77 | |

Acceptance median 0.06; tau_max median 599; steps/tau 12.

**H2 is the problem.** In the PDS patterns H2O has an m/z 2 peak (0.94% of base) with a
sigma_ln 0.5 prior. At a water peak of 1e6 counts that peak alone is about 7.5e3 ±50%
counts, which matches or exceeds the H2 signal for H2 up to about 1e-2. So H2 becomes
degenerate with that one nuisance. A worked case (seed 2006): the true multiplier was
drawn at u = +1.9 (97th percentile), and the H2 posterior correctly ends where u reaches
its prior edge. Low-H2 truths fall back to the prior, as NH3 does above. The low
acceptance and N/tau about 12 mean mixing is marginal on this harder, more degenerate
posterior.

Treat this check as **not passed**. It shows that, with INMS-style patterns, the
H2O→H2+ nuisance controls the H2 result. More sampling (or a sampler suited to curved
degeneracies) and a run with truths drawn from the prior itself (an SBC-style check)
are needed before CSN/OSN H2 numbers from this path are trusted.

## Independence statement

No file under `src/` or `tests/`, and no file under `data/raw/inms/`, was opened while
writing or validating this code. Inputs read: FREEZE.md, `data/fragpatterns_nist.csv`,
`data/ionization_xsec.csv` and `data/fragpatterns_inms_pds.csv`.
