# Blind referee report: Cassini INMS plume refit (alien-enceladus)

**What I could and could not check.**
- I had no numpy and no network, so I ran no pipeline code and no pytest. I read all the source in `src/`, `src_affholder/` and `tests/`. I parsed the result JSONs and the `.npz` draws with the standard library only.
- I cannot check the following without `data/raw` and `work/`:
  - window extraction and the L1A counts;
  - the 5449 ± 161 gain measurement;
  - the CAL_05 and CAL_01 parses;
  - the Affholder bit-exact reproduction and its `work/*.npz` samples;
  - whether the "5 s, ~300 counts at m/z 2" claim is true;
  - the git-order claims, beyond commit timestamps.
- Waite 2017's supplement and Affholder 2021's main text were not read by the authors either, so claims about "the published convention" and about Affholder's unit slip are inferences.

## Findings

**MAJOR**

1. **The headline H2 (1.6 % [0.45, 5.8]) depends on A4, and the physical premise of A4 is untested.**
   - A4 sets the OSNB H2O→H2⁺ fraction to 5.4e-4 (Song 2021) instead of the archive's 0.94 %.
   - Table lines 37–39 of `RESULTS.md` show the other choice gives 0.06 % [0, 2.1].
   - The premise that wall-H2 "cannot occur in the open source" is stated in `FREEZE_AMENDMENTS.md:90-95` and is not tested.
   - `PRIOR_ART.md` describes Waite's main OSNB background as thermalized H2O leaking into the open source. That water passes through the same ion source, so water-correlated H2 could arise there too. The pre-plume background window (`spectra.py:BKG_WIN`) cannot subtract it.
   - The author disclosed that they know Waite's values (`FREEZE.md:8-10`). A4 is pre-fit by timestamp, but it is the one choice that moves H2 from ~0 to Waite's range.
   - Bottom line 1 ("uncertain by a factor ~10 at 95 %") is conditional on A4. Under the alternative the H2 interval is open-ended below. State this in the bottom line, not only in the table and the comparison section.

2. **The library choice in A7 drives CH4/H2, and the headline interval omits it.**
   - Per `derived_A6.json`, CH4/H2O is 0.13 % [0.06, 0.23] with the INMS library, 0.11 % [0, 0.28] with the frozen mixture, and 0.016 % [0, 0.34] with NIST.
   - CH4/H2 is 0.084 [0.020, 0.35] for INMS, 0.055 [0, 0.34] for the mixture and 0.011 [0, 0.32] for NIST.
   - The primary library was chosen because C1 passes. But C1 generates data from that same library, so passing is guaranteed by construction.
   - The data's own preference between libraries (log-likelihood on the real spectra) is not reported.
   - The headline table and `STATUS.md` quote only the INMS interval. A reader sees a lower bound on CH4/H2 of 0.02 that the frozen method (the mixture) does not give.
   - Put the mixture row next to the headline, or report the likelihood comparison.

3. **E2 and E3b drop the zero-CH4 draws, which biases the library variants.**
   - `derive.py` uses `ok=(h2>0)&(co2>0)&(ch4>0)` for E2 and `okk=...&(R>0)` for E3b.
   - In `real_csn_A6.npz`, 31 % of the NIST-library E21 CH4 draws are exactly 0. About 15 % of the mixture draws are too. None are zero for INMS, so the primary is unaffected.
   - Those draws are the ones where ΔG → +∞ and where the flux is lowest, so removing them inflates P(ΔG<−20) and the biotic probability in the NIST and mixture rows.
   - "Remains so in every library" (`RESULTS.md:15`) and the "library-dependent" statement in bottom line 3 are therefore not computed correctly for those rows.

4. **The headline ΔG is conditional on M1, and "published convention" overclaims.**
   - The Waite SI was never read (`PRIOR_ART.md:11`). M1 was chosen as the mapping that reproduces Waite's 50–120 kJ/mol (`results/E2C_waite_repro.txt`), and M2 does not reproduce it.
   - Matching a two-number range is a weak validation. The test `test_waite_repro_M1` hard-codes the match, and the CH4/CO2 = 0.4 input is hand-set.
   - Under M2 at 273 K the 95 % upper bound is −19.5 kJ/mol for INMS (−13.8 for NIST), so "robust" fails narrowly.
   - Also, the decision rule is not clear on which case decides. `FREEZE.md:27-28` makes the 273–363 K range the uncertainty case and 273 K a separate "primary", and the frozen verdict for 273–363 K is "inconclusive". Bottom line 2 leads with the 273 K "robust" verdict. Say "Waite-like mapping calibrated to reproduce Waite's range" and lead with the inconclusive pre-registered verdict.

5. **The C1 "coverage" for the CSN quantities H2, NH3 and CH4/H2 is vacuous.**
   - `controls_summary.json` gives median 95 % widths of 10–11 dex for CSN H2, NH3 and CH4/H2. These intervals extend to the 1e-12 floor and cover trivially.
   - `RESULTS.md:67` ("coverage 0.91–0.95 for H2, CH4, CO2, NH3, CH4/H2") should say that only CH4 and CO2 are informative.
   - The spliced R = CSN-CH4 / OSNB-H2 that is actually reported was never tested. E21-CSN CH4/H2 bias is −0.092 against a 0.1 limit.
   - E17 and E18 structures were not run. The E14–18 "secondary" uses E14 thresholds and controls.
   - OSNB coverage is 0.91 and 0.914 at n = 500 (standard error 0.013), against nominal 0.95. The OSNB intervals are slightly anticonservative.
   - The CSN runs have 300 and 200 spectra, below the frozen ≥ 500 per structure.

6. **Hang-up is a systematic outside the interval.**
   - E21 inbound CH4/H2O is 0.21 % (`derived_A6.json`), outbound 0.07 %, and the primary is 0.13 % [0.06, 0.23].
   - No control simulates time-varying composition or hang-up. The shared f(t) exposure (A2.6) is wrong for non-adsorbing species when water desorbs late.
   - The "×2–6 CH4, ×2 CO2" wording is loose. I read ×1.6–4.3 for CH4 and ×2–3 for CO2 from `real_summary_A6.json`.
   - The agreement with Waite's 0.1–0.3 % is therefore partly luck of the window choice. The Limits section discloses this; the headline table should carry it.

7. **Comparison wording is inconsistent and not blind.**
   - A6 says the gain "trap" was relayed from the Antigravity analysis, yet the comparison calls the two "blind pipelines" and counts the gain agreement as corroboration (`RESULTS.md:111`).
   - The text says the archive value 4,459.6 "sits inside both". Our own 5449 ± 161 excludes it by 6σ, and A6 says ~3σ with ±250. These figures need to agree.
   - `gain_check.py` conditions on the C1 rate. That biases C1/C2 upward, and C1 dead-time is not considered. The "Archive facts" bullet ("not 4459.6") presents a statistical-only error as fact. Hedge it.
   - Separately, the second FREEZE-required implementation (`indep/`) has not run on real rows (`README` placeholder), only the Antigravity comparison.

8. **The E3 verdict is uninformative by construction, and the wording over-reads it.**
   - The pooled p99 of CH4/H2 is 317 and the posterior R is below 1, so P_exc = 0 whatever the data are. A5 knew this before the fit.
   - "does not survive (in every variant)" (`RESULTS.md:61`) is literally true only for the pooled and H̄ statistics. H_ab gives 0.35–0.97 and "survives" for the inbound variant.
   - Bottom line 3 reads as a refutation of the CH4 excess. The accurate statement is that Affholder's model has no abiotic ratio ceiling to exceed.
   - The ×1.80 "slip" (100 vs 55.5 mol/kg) is arithmetically consistent with the code, but it is not confirmed against the paper. Call it "an apparent unit inconsistency in the code".
   - E3b posteriors are the nuisance-MC distribution, not likelihood × flat prior. They go through the KDE swap-in as if they were posteriors. The `[:4000]` truncation and the dropped zero draws also matter. Treat the E3b probabilities as illustrative.

9. **The spike removal that halves H2 is not validated.**
   - A generalized ESD (Gaussian assumption) is applied to Poisson per-IP rates in `spectra.py`. Spikes kept gives 2.9 %, spikes removed 1.6 %.
   - No control exercises the ESD step, and the OSNB controls use `drop_spikes_m2=False`, so the control row structure differs from the primary.
   - Test it on synthetic Poisson series with and without injected spikes.

**MINOR**

10. **Nuisance MC and bootstrap.**
    - Nuisance draws are taken from the prior and never reweighted by the data, and the bootstrap is centred on the per-draw MLE. The result is a calibrated, conservative prior-propagation interval, not a posterior.
    - The ×9.6 widening is therefore an upper bound dominated by the τ_H2 [0.25–1] and OS-water-sensitivity priors.
    - Coverage near the c ≥ 0 boundary is untested. C1 truths are ≥ 3e-4, but the reported NH3 upper limit is at a boundary.
    - There are only 200 INMS draws per CSN row.
    - The width ratio is 9.75 in `derived_A6.json` against "×9.6" in the text.

11. **Generator and fitter share the nuisance priors.** This covers patterns, τ_H2 and the OS water sensitivity r in OSNB, and the gain. In C1 the true gain sits at the lower edge of the fitter's prior. Coverage tests the machinery, not the priors.

12. **Detection controls.**
    - The half/half calibration is sound, but 500 spectra give a noisy 99th percentile. The 2.6 % and 2.2 % false rates are about 3.6σ and 2.7σ above 1 %.
    - Thresholds for E17 and E18 are borrowed from E14.
    - C2b contaminants are author-chosen. Their abundances (up to 1e-3) and m/z overlaps largely set the 87 % false rate, so "fragile" should say "under assumed contamination".
    - C5 is not a clean null. E18 has 5321 observed against 3516 expected background counts, and the Pearson χ² is ~25 per row. It shows background drift, not necessarily library incompleteness.

13. **The frozen k_wall CSN nuisance was dropped without an amendment.** A2.5 still mentions it, but `src/` has no k_wall term. CSN H2 is unused, so the impact is small.

14. **E2 physics.** The constant-ΔH ±5 kJ/mol systematic is asserted, not computed. I could not rule out that the neglected ΔCp is larger than that near 363 K. The Plummer–Busenberg coefficients and the SUPCRT ΔGf and ΔHf values match what I remember, and the speciation algebra and sign conventions are correct. I did not independently check the Henry constants (M2), and the activity coefficients for neutral gases are set to 1.

15. **"First" and "new" claims.**
    - "First end-to-end propagation…" is unsupported given Peter 2024 and the Antigravity analysis. Use "an".
    - "Archive facts not stated in the papers we read" is fine only as phrased.
    - The NH3 "not identifiable" claim should be placed explicitly against Peter 2024's significant NH3 at ~1.8 %.

**What holds up**
- The freeze-before-counts ordering is plausible from commit order: FREEZE 10:03, A1 10:23, A2–A4 10:32–10:39, the real-fit pipeline "not yet run" at 10:44.
- The A6 and A7 changes are control-driven, not outcome-driven, and their disclosures are candid.
- The reproduction of Affholder's simulator, as documented in `AFFHOLDER_REPRO.md`, is credible.
- Every number I spot-checked matches the JSONs. That covers H2 1.6 [0.45, 5.8], 2.9 [0.8, 9.7], 0.06 [0, 2.1] and 1.53 [1.34, 1.74] %, CH4/H2 and H2:CH4, ΔG −104 [−142, −51], P = 0.88, the E3 p99 values, and the C2b false rates.

VERDICT: REVISE

That notification is only the background venv/pip install, which was stopped at its time limit. It never produced a working environment because there was no network. It changes nothing in my report, which didn't depend on it. I ran no pipeline code or pytest, only standard-library parsing of the result files, as I said at the top. I'm not restarting it, since the install can't succeed without network access.

VERDICT: REVISE
