# Blind referee report, round 2: Cassini INMS plume refit

I had no numpy, so I ran no pipeline code or pytest. I read the sources and checked every number by parsing the JSON files with the standard library. I could not check the raw data, `work/`, the pytest results, or whether the new optimiser reaches the maximum on real spectra.

## 1. Round-1 items

| # | Status | Evidence |
|---|---|---|
| 1 (H2 depends on A4) | Addressed | `RESULTS.md:17-21` makes bottom line 2 conditional and gives the 0.06 % alternative. `RESULTS.md:~125` (Limits) calls A4 "untested". |
| 2 (library choice) | Addressed, with a caveat on the likelihood reading (3a) | The three-library table is at `RESULTS.md:41-47`. The likelihood comparison is in `library_likelihood.json`. |
| 3 (zero-CH4 draws dropped) | Fixed in the code | `derive.py` keeps zero draws, and the sign was corrected in A9. I found a residual convention issue (3d). |
| 4 (ΔG conditional on M1) | Addressed | `RESULTS.md:11-16` leads with the inconclusive pre-registered verdict, names M1 as Waite-like, and gives the M2 bounds. |
| 5 (C1 coverage vacuous) | Mostly addressed | C1splice is added (0.944). `RESULTS.md:~66` says only CH4 and CO2 coverage is informative. E17/E18 structures are still not run. The CSN n of 300 and 200 is below the frozen ≥500 and is not flagged as a deviation. |
| 6 (hang-up) | Addressed | The ratios and the systematic paragraph are in `RESULTS.md:52-56`. |
| 7 (comparison wording) | Mostly addressed | The gain item is marked "not blind" and the 4459.6 claim is hedged. `RESULTS.md:139` still says "Two blind pipelines". |
| 8 (E3 reading) | Addressed | Bottom line 3 says there is "no abiotic ceiling". "Apparent unit inconsistency" is used. E3b is labelled post hoc. `AFFHOLDER_REPRO.md:29` still states the ×1.80 as fact. |
| 9 (ESD) | Partly addressed | `esd_test.py` was added. See 3b. |
| 10–15 (minors) | Addressed or disclosed | k_wall is in A8.5. The ΔCp check is in A8.6, and I recomputed it as +0.5 and +3.2 kJ/mol. "First" became "An". Shared nuisance priors are disclosed. |

## 2. Numbers against the JSON files

Everything below matches unless it is flagged.

- **Three-library table:** all abundance and CH4/H2 entries match `derived_A9.json`.
  - The "same" for H2/H2O in the mixture and NIST columns is not literal. The H2 upper bound is 6.07 % for INMS-index draws and 5.36 % for the mixture in `derived_A9.json`.
  - 5.8 % is `real_summary_A9.json` "OSNB primary" (5.82). The CH4/H2 interval is built from the 6.07 draws, so the two do not share one H2 distribution. MINOR.
- **ΔG table and M2 bounds:** all match.
  - 273–363 K: −74 [−129, +7] with P20 0.88 (INMS), −80 [−180, +7] with 0.89 (mixture) and −86 [−∞, +9] with 0.90 (NIST).
  - 273 K: −104 [−142, −51], −108 [−191, −50] and −113 [−∞, −48].
  - M2 at 273 K: −19.5, −17.8, −16.5.
- **E3:** 317, 443 and 0.035 match. P_exc for H_ab is 0.89, 0.62 and 0.35 across INMS, mixture and NIST.
- **E3b:** P(biotic) at P(B|H) = 0.05 is 0.9993, 0.596 and 0.332. This matches.
- **Hang-up:** the CH4 inbound/outbound ratios from `real_summary_A9.json` are 4.3, 1.9, 1.6 and 6.3. The CO2 ratios are 1.95, 2.3, 1.5 and 2.8. Both match the stated ranges.
  - E21 INMS CH4/H2O is 0.213 % inbound and 0.071 % outbound.
  - CH4/H2 moves by ×1.6 inbound and ×0.57 outbound, which fits "roughly ×1.6 either way".
- **Width ratio:** 9.56, so ×9.6 matches.
- **Library likelihood:** ΔlogL is +16.8k to +31.5k at nominal patterns and +5.5k to +10.4k best-of-200. This matches.
- **ESD test:** 0.31 points removed from clean series, −0.009 dex bias, 100 % recall, and −0.007 to −0.009 dex residual bias. This matches.
- **C1splice:** 0.944, 0.684, −0.045 dex, 1.6 dex. The pre-A9 run gave 0.832 and failed. This matches.
- **`RESULTS.md:6-7`:** "every abundance quantile equals the earlier _A6 run" is true for the primary H2, CH4 and CO2. It is false for some minor-species and "rule" variants.
  - For example, the E17 rule-variant CH4 2.5 % quantile moved from 2.1e-4 to 3.8e-4.
  - The sentence in `FREEZE_AMENDMENTS.md` (A9) is worded correctly: it says "derived_A9.json … printed precision". MINOR.

## 3. New or remaining issues

**3a. MINOR (verging on MAJOR to disclose): the library-likelihood reading.**
- The ΔlogL of 1e4–3e4 comes from channels with about 1e6 counts, such as H2O, CO2 and N2. Those are not the m/z 15–17 channels that decide CH4 and NH3.
- The "best of 200" figure is a random search over prior draws, not an optimum, and it is not equal-effort between libraries.
- "The real data prefer them too" (`RESULTS.md:~76`) and A8.2's "supports A7 on data grounds" over-read this. The result shows the instrument's own patterns fit the dominant channels better. It does not show the CH4 pattern is better.
- A fit restricted to the m/z 12–17 channels would be informative.
- The "preference, not goodness-of-fit" caveat is present.

**3b. MINOR: ESD validation.**
- The real series loses 4 of 58 points. The Poisson null removes 0.31 on average, and P(any) is 0.23, so 4 is far in the tail.
- The test therefore cannot separate real spikes from model mismatch. The text half-says this, but it leaves the A8 heading "validated" standing.
- Injected spikes were 5–30 times Neff, which are easy to detect, and Neff comes from the MAD of the real series.
- Keeping the "spikes kept" row in the headline table is the right mitigation. Bottom line 2 quotes only 1.6 % [0.45, 5.8], and a spikes-kept interval of [0.8, 9.7] is not mentioned there.

**3c. MINOR: C1 criteria and the C1 re-run.**
- Re-running E21-CSN with the fixed fitter moved CH4/H2 bias from −0.092 (PASS) to −0.175 (FAIL). The earlier pass was an artefact of the stalled fitter.
- The disclosure at `RESULTS.md:~67` is adequate, because CSN-only CH4/H2 is not reported.
- E21 CH4 coverage of 0.90 sits exactly at the frozen lower limit, with n = 200 (SE ≈ 0.02).
- Say that the CSN controls are below the frozen n ≥ 500.

**3d. MINOR: ΔG convention for CH4 ≈ 0.**
- After the sign fix, the ~31 % of NIST draws with CH4 ≈ 0 count as ΔG = −∞.
- This lifts P20 to 1.00 and makes the 97.5th percentile effectively the ~96th percentile of the positive-CH4 draws.
- The mathematics is right. But "robust in all libraries" went from "library-dependent" (A8) to "robust" (A9) on a convention that applies to a third of the NIST draws.
- The upper bounds of −49.5 and −48.2 are fine to quote. Note that P20 = 1.00 is inflated by the −∞ draws.
- A6 and A9 upper tails are identical, which I confirmed.

**3e. MINOR: wording that is still inconsistent.**
- `RESULTS.md:139` says "Two blind pipelines". Lines 145–146 say the gain item is not blind.
- `AFFHOLDER_REPRO.md:29` says "The correct value is 55.5 … high by a factor of 1.80" as fact. `RESULTS.md` says "apparent".

**3f. A9 optimiser (`fit_mc.py:40-70`, `_negll` at lines 18-27).**
- **The design is sound.**
  - It starts EM from a strictly interior point, which is monotone and cannot be pinned at 0.
  - It then runs L-BFGS-B on a finite-gradient objective, where log λ is continued linearly below 1e-9.
  - It then runs EM again, and keeps the best candidate by exact logL.
- **It cannot do worse than its own EM start,** but it can in principle do worse than the old optimiser. The old one warm-started L-BFGS from c0, while the new one only floors c0 for EM. EM is sublinear, and 3000 iterations followed by L-BFGS are not guaranteed to reach the old optimum.
- **Coverage:**
  - The only regression test is one replayed spectrum, which asserts L ≥ the hand-computed value.
  - A8/A9 report ΔlogL = 0.000 against the old fitter at nominal patterns on the real E21 OSNB and E14/E17/E18/E21 CSN data.
  - There is no check over the nuisance and bootstrap draws that actually feed the intervals.
  - I recommend asserting logL_new ≥ logL_old on a sample of nuisance draws.
- **LRT:** `lrt` clips to `max(0, …)`. A failed reduced fit would inflate the LRT and a failed full fit would hide it.
- **Old-fitter controls:**
  - C1 E14, C1mix, C2, C2b, C3 and C5 used the old fitter. This is disclosed at `RESULTS.md:~131-135`.
  - Bottom line 4 quotes the C2b rates (23–87 %) and the C5 result with no such caveat. A stalled fit can move counts onto spurious species, so those rates could change in either direction.
  - They support only negative statements, so this is not blocking. Add the caveat to bottom line 4 or to the controls bullets.

**3g. Overclaim check.**
- "Inconclusive" is correct and is placed first.
- "Conditional on A4" is stated honestly.
- "Robust" is correctly confined to 273 K with the Waite-like mapping, and M2 is shown.
- The comparison section is acceptable once 3e is fixed.
- I found no FATAL issue.

No FATAL findings. No MAJOR findings remain open beyond the disclosures noted above (3a and 3f are the nearest).

VERDICT: MINOR REVISION
