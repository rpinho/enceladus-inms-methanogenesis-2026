# FREEZE — alien-enceladus (lane 1213)

Written 2026-12-13 before any INMS or CDA count value was read, plotted or summed.
Data downloads (files, labels, row counts, column names) may happen in parallel; the
counts themselves are not opened until this file is committed. Any later change is an
amendment in FREEZE_AMENDMENTS.md with its reason, and is disclosed in the write-up.

Disclosure: I know the published values (Waite 2017: H2 0.4–1.4 %, CO2 0.3–0.8 %,
CH4 0.1–0.3 % in E21; Peter 2024 re-fit; Affholder 2021 conclusion). The pre-registration
fixes the method and thresholds, not the answer.

## Question
What do the public Cassini plume measurements actually constrain about habitability and
possible biology at Enceladus, once the mass-spectral degeneracies are propagated?

## Estimands
- **E1 (composition).** Mixing ratios relative to H2O of H2, CH4, CO2, NH3 (plus CO, N2,
  C2H4, HCN, C2H2, H2S, CH3OH, H2CO, C2H6, C3H6, C3H8, O2, Ar as nuisance/minor library
  species) for each flyby: E14, E17, E18 (closed-source neutral, CSN) and E21 (open-source
  neutral, OSNB/OSNT, whichever is in the archive). Reported as posterior median and 68/95 %
  credible intervals, marginalised over the nuisance parameters listed under Method.
  Derived: **R = CH4/H2** and CO2/H2, CH4/CO2.
- **E2 (energy).** Gibbs energy of hydrogenotrophic methanogenesis
  CO2(aq) + 4 H2(aq) → CH4(aq) + 2 H2O(l), ΔG = ΔG°(T) + RT ln[a_CH4 / (a_CO2 a_H2^4)],
  using dissolved activities derived from the plume ratios by **the same mapping as Waite
  et al. 2017 (SI)**, recorded in PRIOR_ART.md before our fit is run. Uncertainty
  propagated from (i) our E1 posteriors, (ii) T uniform 273–363 K (primary T = 273 K
  reported separately), (iii) pH uniform 8.5–11.5 for the CO2(aq)/DIC speciation where
  the mapping uses it, (iv) the absolute-concentration scaling of the mapping, varied over
  the range Waite used. Report posterior of ΔG and P(ΔG < −20 kJ/mol) (a commonly used
  minimum for life; also report P(ΔG < 0) and P(ΔG < −10)).
- **E3 (CH4 excess).** Whether the plume CH4 relative to H2 exceeds what abiotic
  serpentinization produces. Statistic: P_exc = posterior probability that the observed
  R = CH4/H2 exceeds the upper end of the abiotic range quoted by Affholder et al. 2021
  (value transcribed into PRIOR_ART.md before our fit is run). If Affholder's abiotic
  prediction is given as a distribution in CH4 escape rate rather than R, we convert with
  their own H2 escape rate and say so.
- **E4 (descriptive, secondary).** Phosphate- and organic-bearing grain fractions from
  public CDA spectra if the archive supports classification; otherwise we report the
  published values (Postberg 2018/2023) with no new claim.

## Decision thresholds (frozen)
- E3: P_exc ≥ 0.95 → "the CH4 excess survives the degeneracies"; P_exc ≤ 0.50 →
  "the CH4 excess does not survive"; otherwise "inconclusive". Also reported: how much the
  degeneracy widens the R interval relative to the fixed-pattern fit (ratio of 95 % widths).
- E2: 95 % upper bound of ΔG < −20 kJ/mol → "energy available to methanogens is robust";
  P(ΔG < −20) < 0.5 → "not robust"; else "inconclusive".
- Minor-species detection: a species counts as detected only if its likelihood-ratio
  statistic (full fit vs fit with that species removed, nuisances re-optimised) exceeds
  the 99th percentile of the same statistic in the null controls (C2), AND its 95 % lower
  credible bound exceeds 10 % of its median.

## Data
- PDS PPI Cassini INMS L1A (CO-S-INMS-3-L1A-U-V1.0 or successor), flybys E14 (2011-274),
  E17 (2012-087), E18 (2012-105), E21 (2015-301); provenance and sha256 in
  data/INMS_INVENTORY.md.
- Plume window: spectra (or mass-sweep segments) within the contiguous interval around
  closest approach where m/z 18 counts exceed 10× the median m/z 18 count of the
  background window. Background window: 15 to 5 min before closest approach (same source
  and mode). Background-subtracted per m/z channel.
- Fragmentation patterns: NIST 70 eV EI library (data/fragpatterns_nist.csv) and, where
  published, INMS-measured patterns (data/fragpatterns_inms.csv). Ionization cross
  sections: data/ionization_xsec.csv.
- CDA: whatever public spectra are found (data/CDA_AND_FRAG_INVENTORY.md).

## Method (E1)
Forward model per spectrum segment: expected counts at integer m/z channel m
  λ(m) = B(m) + T(m) Σ_i n_i σ_i P_i(m)
with n_i relative densities (n_H2O ≡ 1 scale × overall amplitude A), σ_i the 70 eV total
ionization cross section, P_i the normalised fragmentation pattern, T(m) a smooth mass
transmission (log-linear in m, slope free with weak prior), B(m) the background.
Poisson likelihood (or Gaussian on counts if the product is already rate-corrected; use
whichever the label specifies, and say which).

Nuisance parameters, all marginalised with emcee (or dynesty) MCMC:
1. **Pattern uncertainty**: each secondary-peak ratio of each species gets a log-normal
   multiplier, σ_ln = 0.25 (0.15 for H2O and CO2, whose INMS patterns are better known;
   0.5 for the H2O→m/z 2 (H2+) ratio). Patterns are renormalised after perturbation.
2. **Library choice**: fits run with NIST and with INMS-measured patterns (where they
   exist); final posterior = equal-weight mixture, and both are also shown.
3. **Sensitivity**: per-species multiplicative factor on σ_i, log-normal σ_ln = 0.2.
4. **H2 artefact** (CSN flybys): an extra H2 term proportional to the H2O signal,
   k_wall × n_H2O, k_wall ≥ 0 log-uniform prior over [1e-4, 1e-1]. Consequence frozen:
   CSN H2 is only an upper bound unless k_wall is constrained by the data; the primary
   H2 and R values come from E21 (open source). CSN-derived R is reported as secondary.
5. Transmission slope and background scaling.

Abundance priors: log-uniform over [1e-7, 1] relative to H2O for every library species.
Fixed-pattern fit (all nuisances at nominal) is also run, to quantify how much the
degeneracy widens each interval.

## Controls (must pass before any real result counts)
- **C1 recovery**: ≥ 500 synthetic spectra drawn from known compositions (H2O-dominated,
  CO2, CH4, NH3, H2 and minor species log-uniform in 1e-5–3e-2), generated with patterns
  drawn from the nuisance priors (generator ≠ fitter nominal), realistic count levels and
  Poisson noise. Pass: 95 % credible-interval coverage of log R and of log n for H2, CH4,
  CO2, NH3 between 90 % and 99 %; median |bias| in log10 < 0.1 for species ≥ 1e-3.
- **C2 null**: ≥ 500 synthetic spectra with only H2O, CO2, CH4, NH3, H2 (+ CO, N2 at
  pattern level), fitted with the full library. Pass: per-species false-detection rate
  under the detection rule ≤ 2 % (it is calibrated at 1 %); the fitter must not invent
  minor species.
- **C3 injection**: minor species injected at 1e-4, 3e-4, 1e-3 relative to H2O; report
  recovery fraction versus level (no pass threshold; it defines what we could see).
- **C4 reproduction**: run the fitter with fixed nominal patterns on E21 and compare to
  Waite 2017 ranges. Disagreement does not invalidate the method but must be explained.
- **C5 scrambled**: background-window spectra fitted as if plume: no plume species
  should be "detected".
- Unit tests for the forward model (pattern normalisation, cross-section scaling,
  background subtraction) in tests/.

## Swarm / independence
At least two independent fitter implementations (different code paths: an MCMC sampler
and a profile-likelihood/bootstrap fitter written separately) on E1; disagreement beyond
their stated intervals is investigated before reporting.

## Referee and release
Blind clean-room referee (`clean-room -- claude -p`) with only the repo; at most 3 rounds;
only FATAL blocks. Release (GitHub + Zenodo DOI) only via the science-publish skill after
PASS and an egress-gate PASS. A null or inconclusive outcome is reported as such.
