# FREEZE amendments

## A1 (2026-12-13, before any INMS count was opened)
Reason: PRIOR_ART.md found that (1) the Waite 2017 supplement, which holds the exact
plume-to-ocean activity mapping, is paywalled and the SwRI mirror timed out; (2) Affholder
2021's abiotic range is not quoted in any text we could read, but their code and inputs are
public (gitlab.com/antonin.affholder/enceladus_bayesian_methanogenesis).

Changes:
- **E2 mapping.** Waite's stated conditions (main text p.4): 273 K, 1 bar, chlorinity
  0.1 molal, total dissolved carbonate (DIC) 0.03 molal, pH 9–11, CH4/CO2 from the plume.
  We implement two mappings and report them separately (not mixed):
  (M1, "Waite-like") dissolved ratios equal plume ratios: a_CO2 = γ·m_CO2(aq) from DIC
  speciation at the given pH; a_H2 = a_CO2·(H2/CO2)_plume; a_CH4 = a_CO2·(CH4/CO2)_plume.
  (M2, "Henry") plume ratios are partial-pressure ratios of gas in equilibrium with the
  ocean: dissolved ratios = plume ratios × K_H(i)/K_H(CO2) at 273 K.
  Reproduction control E2-C (no data): with Waite's Table 1 nominal ranges, M1 must give
  an affinity range overlapping Waite's 50–120 kJ/mol at pH 9–11; we report how close
  each mapping comes. The E2 decision threshold applies to M1 (the published convention);
  M2 is reported as a systematic.
- **E3 abiotic range.** "Upper end of the abiotic range" = the 99th percentile of CH4/H2
  simulated by Affholder's abiotic models (uninhabitable H̄ and abiotic-habitable H_ab, their
  default priors, corrected eq. 17), run from their public code (AFFHOLDER_REPRO.md). We
  additionally evaluate their model likelihoods with our propagated observation posterior
  in place of the uniform Waite box. If the code cannot be run, E3 falls back to comparing
  our propagated R interval with the Waite interval that Affholder used, and the outcome is
  labelled "inconclusive (abiotic range unavailable)".
- **Low-mass fragments.** NIST EI spectra omit m/z 1–2 (and some 12–14) peaks; these come
  from published partial-ionisation cross sections (data/fragpatterns_lowmass.csv, sources
  listed there). Their uncertainty uses the frozen pattern priors (σ_ln 0.25; 0.5 for
  H2O→m/z 2).
- **Memory.** Orchestrator cap 0.5 GB per process (was 4 GiB); no effect on method.

## A2 (2026-12-13, after reading labels, calibration tables and scan structure; before any composition fit or count summary)
Reason: the archive's structure (INMS_INVENTORY.md; PDS CAL_01/CAL_05; IDL library) settles
details FREEZE did not specify.
1. **Library 2 = INMS-measured closed-source patterns and sensitivities** (PDS
   EXTRAS/SOFTWARE/2004001_CAL_05.CSV, data/fragpatterns_inms_pds.csv). Species absent there
   (H2S, CH3OH, H2CO) take NIST patterns with sensitivity = σ_70eV × (median S/σ over common
   species). For library 2, c_i ∝ n_i S_i at the major peak.
2. **Counters**: C1 counts are used when the C1 rate < 5×10^5 s^-1; otherwise C2 counts with the
   archive's gain 4459.6 (IDL inms_compute_density.pro; its rollover limit is 1.5×10^6 s^-1, we
   stay 3× below it for dead-time). The likelihood is Poisson on whichever counter is used.
3. **Closed-source ram enhancement**: densities from CSN are divided by the archive's ram
   coefficient (inms_ram_coefficient.pro; Ta = 273 K, Tl = 300 K, speed and ram angle from the
   L1A geometry), which scales roughly as sqrt(m). OSNB (beam) has no ram factor.
4. **E21 open-source neutral beam** measures only m/z 2, 18, 28, 44. Fit species: H2O, H2,
   CO2 and one lumped m/z-28 term. OS sensitivities from CAL_01 (H2 1.82e-4, CO2 1.67e-4).
   There is no OS water sensitivity in the archive: S_OS(H2O) = S_CS(H2O) × r with r log-normal,
   median 0.45 (median OS/CS ratio over the 8 calibrated gases), σ_ln = 0.35. The H2O→m/z 2 OS
   fraction uses the CS value (0.0094) with the frozen σ_ln = 0.5. Rows in the velocity-stepped
   scan (velocity_comp > 9 km/s) are excluded.
5. **CH4/H2 splice** (as Waite 2017): R = (CH4/H2O)_CSN / (H2/H2O)_OSNB. Primary: E21 CSN CH4 with
   E21 OSNB H2 (same pass). Secondary: the E14/E17/E18 CSN CH4 mean (Waite's choice) with E21 H2.
   CSN-only H2 (with the k_wall term) is reported for each flyby as a check.
6. **Time variation**: within the plume window, λ(m, t) = B(m) + f(t)·Σ c_i X_i(m), with f(t) the
   m/z 18 rate profile (C2-scaled where needed) linearly interpolated, so each channel's expected
   summed counts use its exposure E(m) = Σ f(t_IP). Composition is assumed constant over the window;
   checked by fitting inbound and outbound halves separately.
7. **H2 spikes** (grain impacts; Waite excluded 8 spikes found by a generalized ESD test, which carried
   about half the m/z 2 counts): primary follows Waite (generalized ESD, α = 0.05, at most 10
   outliers, on the m/z 2 OSNB series inside the plume window); the result with spikes kept is
   reported alongside.
8. Synthetic controls use the real channel sets (CSN: E14/17/18 m/z 1–8, 12–99; E21 CSN 1–8, 12–60;
   OSNB 2, 18, 28, 44) and the real m/z 18 count level and background per window; only those
   amplitudes are read from the data before the controls pass.

## A3 (2026-12-13, after viewing only the m/z 18 time profiles, which A2.8 allows; before any composition fit)
Reason: (a) in closed source the m/z 18 rate stays above 10x background for >20 min after CA
(water adsorbed on the antechamber walls desorbs slowly, the known INMS "hang-up"), so the frozen
contiguous-window rule runs to the end of the extraction (E14, E17, E21 CSN) and would include gas
that is not plume composition; (b) in OSNB the m/z 18 rate is modulated 0 to max every ~1.4 s by
the velocity-filter sawtooth sweep (±2 km/s, Waite 2017 fig. S9), so the contiguous rule breaks at
the sweep minima and gives a ±1.6 s window.
1. **CSN window**: from the frozen rule's start to the first time after the m/z 18 peak when the
   m/z 18 rate (1.5 s running median) falls below 10 % of its peak. Variants reported: ±30 s
   around CA; inbound only (t < 0; least affected by hang-up); the frozen rule as written.
2. **OSNB window**: Waite's published -1 s to +4 s (reproduction convention). Variant: -8 s to +8 s.
3. **OSNB exposure**: f(t) is the m/z 18 envelope (running maximum over 1.5 s, i.e. over one sweep)
   rather than the point-interpolated rate, so the sweep modulation is averaged.
4. **OSNB relative transmission**: the sweep-averaged transmission of H2 relative to H2O depends on
   their different thermal angular/velocity spreads, which Waite computed by ray tracing (not in the
   archive). Nuisance τ_H2 = <T_H2>/<T_H2O>, log-uniform on [0.25, 1.0] (angular acceptance loses
   more of the broad H2 distribution; the ±2 km/s sweep spans most of both velocity distributions).
   The same τ applies to the H2O→m/z 2 fragment? No: fragments keep the parent's velocity and angle,
   so the H2O fragment at m/z 2 has the H2O transmission (τ = 1). Consequence stated now: our OSNB
   H2/H2O carries this factor-of-4 prior unless the data constrain it; a check uses the phase-resolved
   m/z 2 signal (native H2 should be less sweep-modulated than the H2O fragment).

## A4 (2026-12-13, before any composition fit)
Reason: data/fragpatterns_lowmass.csv gives the 70 eV H2O→H2+ (m/z 2) partial-ionisation ratio as
5.4e-4 of m/z 18 (Song et al. 2021 JPCRD 50:023103, Table 12, ±14 %), 17× below the INMS closed-source
lab pattern (0.94 %, CAL_05). The closed-source value includes H2 made from water on the titanium walls
(the effect Waite 2009/2017 describe), which cannot occur in the open source, where the beam is ionised
without wall contact.
- **OSNB H2O→m/z 2**: primary = Song 2021 value 5.4e-4 with σ_ln = 0.5 (replacing A2.4's use of the CS
  value). Variant reported: the CAL_05 CS value 0.0094 (an upper bound on the fragment, i.e. a lower
  bound on native H2).
- Cross sections: where data/ionization_xsec.csv lists several values for one species, the NIST BEB
  70 eV value is used (one consistent method).

## A5 (2026-12-13, before any composition fit; disclosed additions, the frozen tests are unchanged)
Reason: AFFHOLDER_REPRO.md (their code, commit 337953c, simulator reproduced exactly) shows their abiotic
models put no physical ceiling on CH4/H2: vent-fluid H2 and CH4 are independent log-uniform draws, and the
abiotic models lose only on absolute CH4 flux (prior cap [CH4] ≤ 1e-4 mol/kg at a fixed 5 GW hotspot).
Their observed flux bounds are also high by ×1.80 (100 vs 55.5 mol/kg water).
- **E3 as frozen (A1)** is computed unchanged: abiotic upper end = 99th percentile of CH4/H2 over their
  H̄ and H_ab simulations pooled (standard scenario). We also report each model separately.
- **Added C2b control** (out-of-library contaminants in the null) and its consequence: if the C2-calibrated
  detection rule fails C2b, minor-species "detections" in real data are reported as not robust to library
  incompleteness, whatever their LRT.
- **Added E3b (post-hoc, labelled so)**: their model likelihoods recomputed with our propagated ratio
  posteriors in place of the uniform Waite box (src_affholder/affholder_like.py, joint two-flux mode), with
  fluxes = ratio × water rate. Water rate: their value 6.307e11 mol/yr and the corrected 3.50e11 mol/yr
  (×1/1.80), both shown.

## A6 (2026-12-13, while the first real fit was running and before any of its output was read)
Reason: orchestrator relayed a methodological trap from the independent Antigravity analysis (wrong C1/C2
gain). Our A2.2 uses the archive's flight value 4459.6. Our own empirical check on these four flybys
(pooling C1 and C2 sums for IPs selected on C1 rate only, 5e4–2e6 s^-1; src/gain_check.py) gives
C1/C2 ≈ 5,400 ± 250, ~20 % above the archive value (≈3σ).
- **Gain nuisance**: every CSN draw now samples the C2 gain G uniform on [4460, 5700] (covering the archive
  and empirical values) and rescales counter-2 rows by 4459.6/G. This is the run reported as primary;
  the first run (fixed 4459.6) is kept as the A2.2-as-written variant.
- Permanent test: tests/test_gain.py checks that the empirical pooled gain on E14–E18 lies inside the
  nuisance range.

## A7 (2026-12-13, after controls C1mix and C2b; real-fit outputs exist on disk but none has been read)
Reason: control C1mix (synthetic spectra generated with the INMS-measured patterns, fitted with the frozen
equal INMS+NIST mixture) fails the frozen C1 criteria for CH4 (bias −0.153 dex, 95 % width 9 dex: in NIST-library
draws CH4 goes to zero and NH3 absorbs m/z 15–17; NIST CH4 15/16 = 0.89 vs INMS 0.73) and for H2/NH3. Control C1
with the INMS library alone passes. Library choice is a model uncertainty that coverage tests cannot calibrate
(the generator decides which library is "right").
- **Primary CSN posteriors = INMS library** (the instrument's own flight-model calibration, PDS CAL_05), the
  configuration that passed C1. The frozen equal mixture and the NIST-only fit are reported alongside as the
  library systematic, with every E2/E3 verdict evaluated for all three; any verdict that differs between them
  is reported as library-dependent. (Implementation: fit_real alternates libraries by draw index, even = INMS,
  odd = NIST, so all three come from the same run.)
- **C2b consequence (A5) triggered**: with 3–5 out-of-library species at 3e-5–1e-3, the C2-calibrated rule
  gives false detections of C3H6 87 %, C2H2 82 %, Ar 59 %, C3H8 58 %, CH3OH 36 %, HCN 29 %, H2CO 23 %, C2H6 12 %,
  C2H4 9 %, H2S 1 %, O2 0 %. Minor-species detections in real CSN data are therefore reported as not robust to
  library incompleteness (only H2S and O2 survive the test). CH4/CO2/NH3 recovery under contamination:
  95 % coverage 0.86/0.92/0.92, bias ≤ 0.02 dex.

## A8 (2026-12-13, after referee round 1; every real-data output had already been read — post-referee, disclosed)
Nothing below changes a frozen estimand, prior or threshold; it fixes one bug and adds checks the referee asked for.
1. **Zero-abundance draws kept (bug fix, referee MAJOR 3).** derive.py had dropped Monte Carlo draws with
   H2, CO2 or CH4 = 0 before computing ΔG and the E3b model probabilities, which biased the mixture and NIST
   rows. Such draws now count as ΔG = +∞ (no energy) and enter E3b with fluxes floored at 1e-8. INMS rows are
   unchanged (no zero draws). Mixture and NIST rows change: ΔG at 273 K becomes *inconclusive* for both
   (P(ΔG < −20) = 0.85 and 0.69; 95 % upper bound +∞), so the 273 K verdict is **library-dependent**.
2. **Real-data library preference (referee MAJOR 2).** src/library_likelihood.py: Poisson log-likelihood of
   the real CSN rows, INMS vs NIST patterns. ΔlogL(INMS − NIST) = +16,800 to +31,500 at nominal patterns and
   +5,500 to +10,400 for the best of 200 nuisance draws, on each of E14/E17/E18/E21. The data prefer the
   instrument's own patterns by a wide margin on every flyby. Counts are ~1e6 per spectrum and neither
   library fits to the Poisson floor, so this is a preference, not a goodness-of-fit pass. Referee R2: the margin
   comes mostly from high-count channels, not m/z 15–17, so it does not by itself support the CH4 pattern; the mixture/NIST rows stay in the tables as the library systematic.
3. **C1splice (referee MAJOR 5).** A new control on the reported quantity itself: one composition generates
   both the E21 CSN and E21 OSNB synthetic spectra; the two fits are spliced exactly as the real R. See
   results/controls_summary.json, key "C1splice E21-splice". CSN-only coverage for H2 and NH3 is vacuous
   (intervals ~10 dex wide); only CH4 and CO2 coverage is informative there, and RESULTS says so.
4. **ESD spike step tested (referee MAJOR 9; not a validation, see R2).** src/esd_test.py: the real E21 OSNB m/z 2 layout (58 samples),
   Poisson counts at the observed level, 2000 trials each. Clean series: 0.31 points removed on average, ratio
   bias −0.009 dex (the interval is 1.17 dex wide). With 1/3/6 injected spikes: recall 100 %, residual bias
   −0.007 to −0.009 dex. The test does not model the velocity-sweep modulation, so the four points ESD removes
   from the real series may be sweep peaks rather than spikes; the "spikes kept" variant (2.9 %) stays in the
   headline table as that bound.
5. **k_wall disclosure (referee MINOR).** FREEZE.md §4 specified a separate wall-H2 term k_wall × n_H2O. The
   implementation instead carries it in the H2O m/z 2 pattern element with σ_ln = 0.5 around the CAL_05 value
   (0.94 %), which is the same linear term with a log-normal instead of a log-uniform prior. CSN H2 is not used
   for any reported number, so no result depends on this; it is disclosed here instead of silently changed.
6. **ΔCp check (referee MINOR).** With 25 °C aqueous heat capacities (SUPCRT92-type values: CH4(aq) 277,
   CO2(aq) 243, H2(aq) 167, H2O(l) 75 J mol⁻¹ K⁻¹; ΔCp ≈ −483 J mol⁻¹ K⁻¹, held constant), the term neglected
   by the constant-ΔH ΔG°(T) is +0.6 kJ/mol at 273 K and +3.3 kJ/mol at 363 K, inside the ±5 kJ/mol carried.
7. **Fresh-clone reproduction.** A clean clone, starting from the raw PDS files, re-ran extract → tests → fit_real
   → derive and gave real_summary_A6.json and both posterior npz files byte-identical to the committed ones.

## A9 (2026-12-13, after referee round 1 and after the first C1splice run — post-referee, disclosed)
**Fitter bug found by the C1splice control.** The first C1splice run (results/C1splice_E21-splice_seed40000_n500_preA9.json)
covered CH4/H2 in only 63 % of cases (75 % once NaN upper quantiles, i.e. +∞, were scored correctly). Replaying
60 seeds showed the CSN CH4 marginal covered (0.97) but the OSNB H2 marginal did not (0.77): in spectra with
OSNB CO2 ≲ 0.12 % about half the H2 draws came out exactly 0 despite clear m/z 2 counts. Cause: in
src/fit_mc.py:poisson_mle, when every species feeding a row with zero background (m/z 44 here) reached the
bound, λ was clipped to 1e-300, the gradient became ~1e300, L-BFGS-B's line search failed, and the
multiplicative EM polish cannot move a component off exactly 0, so the fit stopped far from the optimum
(on one replayed spectrum: logL 138,602 vs ≥ 140,713 by hand). C1 OSNB had passed (0.91) because its CO2
prior (≥ 0.1 %) rarely reached that regime.
- **Fix**: EM from a strictly interior start, then L-BFGS-B on a negative log-likelihood continued linearly
  below λ = 1e-9 (finite gradient), then EM again; the best point by the exact logL is kept. Regression test
  tests/test_forward.py::test_mle_zero_background_row_regression uses the replayed spectrum.
- **Real data**: at nominal patterns the fixed and old fitters give identical maxima (ΔlogL = 0.000) on E21 OSNB
  and E14/E17/E18/E21 CSN. The full real fit is re-run with the fixed fitter (tag _A9) and compared with _A6;
  controls C1splice and C1 E21-osnb are re-run. Other controls (C1 CSN, C2, C2b, C3, C5) used the old fitter;
  RESULTS states which.
- **Real fit re-run (_A9, 2026-12-14)**: every abundance and ratio quantile in derived_A9.json equals _A6 to
  printed precision (H2/H2O 1.635 %, CH4/H2O 0.133 %, CH4/H2 0.0835, same intervals). Where the old fitter
  returned an exact 0, the fixed one returns a tiny positive value.
- **A8.1 sign error corrected.** A8 scored draws with CH4 = 0 as ΔG = +∞. That is the wrong limit: ΔG = ΔG° +
  RT ln[CH4/(CO2·H2⁴)] → −∞ as CH4 → 0 (only H2 → 0 or CO2 → 0 gives +∞). The A9 re-run made this visible,
  because tiny positive CH4 gave very negative ΔG while exact zeros had been set to +∞. derive.py now uses the
  mathematical limits for both. Consequence: the mixture and NIST 273 K verdicts return to *robust* (95 % upper
  −49.5 and −48.2 kJ/mol), so the 273 K verdict is robust in all three libraries, and the A8 statement that
  it is library-dependent is withdrawn. The pre-registered 273–363 K verdict stays *inconclusive* in all three.
  A6 and A9 give identical upper tails; only the lower tails differ (−∞ vs finite).

## R2 response (2026-12-14, referee round 2 = MINOR REVISION, no FATAL)
Wording fixes only, plus one check: src/mle_compare.py compares the A9 optimiser with the pre-A9 one
(src/fit_mc_preA9.py, kept verbatim) on 200 nuisance draws × (real counts, Poisson resample) per spectrum, for
E21 OSNB and E14/E17/E18/E21 CSN: the new logL is never lower by more than 4e-4; the old one stalled once in 400
E21 OSNB fits (new better by 3,829). The CSN C1 controls ran n = 300/200, below the frozen 500 (deviation, disclosed).

## v1.1 corrections (2026-12-14, after release; from a prior-art audit)
- The ×1.80 factor in Affholder et al.'s flux box (A1/E3b text above, "high by ×1.80") is a plume water-rate choice
  (≈360 kg/s at 55.5 mol/kg, vs the 200 kg/s in their code comment), not shown to be an error. Text elsewhere now
  says so. No number changes: E3b was already shown for both readings.
- The PDS DOI for INMS L1A V2.0 printed in the dataset catalog (10.17189/5nmj-7540) does not resolve; the dataset is
  cited by ID and PDS PPI URL instead (https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V2.0/).
