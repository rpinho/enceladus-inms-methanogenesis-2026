# What the public Cassini INMS plume data constrain about methanogenesis at Enceladus

Lane alien-enceladus (2026-12-13). Pre-registered in FREEZE.md (commit 3b456c2) before any count was
opened; amendments A1–A7 (FREEZE_AMENDMENTS.md) were each committed before the outputs they affect were
read. A8 and A9 (post-referee round 1, disclosed) fix two bugs and add checks. Primary numbers:
`results/derived_A9.json`, `results/real_summary_A9.json` (fixed fitter, A9; the primary H2, CH4, CO2, NH3 and CH4/H2
quantiles equal the earlier _A6 run; a few minor-species and window-variant tails moved). Across 2,000
real-spectrum nuisance and resample fits the new optimiser is never below the old one by more than 4e-4 in
logL (results/mle_compare.json). A fresh clone from the raw PDS files reproduced _A6 byte for byte.
Status: **computed; referee round 1 = REVISE (no FATAL), revised (A8, A9); round 2 = MINOR REVISION (no FATAL), revised; nothing public.**

## Bottom line
1. **The pre-registered energy verdict is inconclusive.** Over the frozen 273–363 K range the
   methanogenesis Gibbs energy is −74 kJ/mol [95 %: −129, +7] (P(ΔG < −20) = 0.88). At 273 K alone, with a
   Waite-like activity mapping (M1, built to reproduce Waite 2017's 50–120 kJ/mol), it is −104 [−142, −51]
   with the instrument's own fragmentation patterns, and the 95 % upper bound stays below −48 kJ/mol with the
   frozen INMS+NIST mixture and with NIST patterns alone. This 273 K result depends on the Waite-like mapping:
   with Henry-law partitioning (M2) the 273 K upper bound is −19.5 kJ/mol (INMS), −17.8 (mixture), −16.5 (NIST).
2. **H2, and with it CH4/H2, is uncertain by about ×10 at 95 % and is conditional on one assumption.**
   H2/H2O = 1.6 % [0.45, 5.8] (E21 open source; 2.9 % [0.8, 9.7] if the four ESD-flagged m/z 2 points are
   kept) assumes the open-source H2O→H2+ fraction is the physical
   value (0.054 %, Song 2021; A4). If the closed-source lab value (0.94 %, which we argue includes wall-made
   H2) applied, H2/H2O would be 0.06 % [0, 2.1]. The archive cannot decide this. CH4/H2 = 0.084 [0.020, 0.35]
   under A4. Most of the width comes from instrument quantities the archive does not contain.
3. **Affholder et al. 2021's model has no abiotic CH4/H2 ceiling for this ratio to exceed.** Their
   uninhabitable simulations reach CH4/H2 ~ 300–440 at the 99th percentile, so the frozen E3 test cannot
   succeed whatever the data (P_exc = 0 for the pooled and H̄ variants; against H_ab alone it is 0.89 / 0.62 /
   0.35 for INMS / mixture / NIST). Their preference for methanogenesis comes from the absolute CH4 flux
   against a prior cap. An illustrative swap-in of our posteriors into their likelihood (E3b, post hoc) keeps
   that flux preference with INMS patterns (P(biotic) = 0.999), but it falls to 0.60 (mixture) and 0.33 (NIST)
   at a low prior on emergence (P(B|H) = 0.05). On the ratio alone their model favours the uninhabitable case.
4. **No minor-species detection survives our controls under assumed contamination.** With 3–5 species we
   chose to leave out of the library, the calibrated detection rule fires 23–87 % of the time for HCN, C2H2,
   C3H6, C3H8, CH3OH, H2CO and Ar, and it fires on background-only windows in 3 of 4 flybys (C5; part of that
   is background drift). These control rates come from the pre-A9 fitter, so they could move either way
   with the fixed one; they support only this negative statement. We claim none, and we suggest published minor-species lists from these spectra get
   an incompleteness test of this kind.
5. **NH3 is not identifiable from closed-source spectra** under realistic H2O fragmentation uncertainty: 95 %
   upper limit 1.0 % with INMS patterns, while NIST patterns alone "detect" 5 %. Peter et al. 2024 report
   1.8 ± 0.1 % with fixed patterns; our limit says that value depends on the pattern choice.

## Numbers (primary: INMS-measured patterns, gain nuisance, E21 OSNB H2, E21 CSN CH4/CO2)
Posterior median [95 % interval]; ratios by number. Library rows use the same run (A7).

| Quantity | INMS (primary) | INMS+NIST mixture | NIST only | Waite 2017 | Peter 2024 |
|---|---|---|---|---|---|
| H2/H2O (E21 OSNB, spikes removed; A4) | 1.6 % [0.45, 6.1] | 1.6 % [0.45, 5.4] | 1.6 % [0.45, 5.8] | 0.4–1.4 % | fixed 0.9 % |
| CH4/H2O (E21 CSN) | 0.13 % [0.06, 0.23] | 0.11 % [0, 0.28] | 0.02 % [0, 0.32] | 0.1–0.3 % | 0.11 ± 0.02 % |
| CO2/H2O (E21 CSN) | 0.31 % [0.16, 0.57] | 0.48 % [0.17, 1.9] | 0.99 % [0.38, 2.2] | 0.3–0.8 % | 0.45 ± 0.04 % |
| NH3/H2O (E21 CSN) | < 1.0 % (95 %) | 1.0 % [0, 16] | 5.4 % [1.7, 17] | 0.4–1.3 % | 1.8 ± 0.1 % |
| CH4/H2 | 0.084 [0.020, 0.35] | 0.055 [0, 0.33] | 0.011 [0, 0.32] | 0.07–0.75 | — |

H2 variants: spikes kept 2.9 % [0.8, 9.7]; H2O→H2+ = closed-source lab value 0.06 % [0, 2.1]; nuisances
fixed (statistics only) 1.53 % [1.34, 1.74]. CH4/H2O from E14/E17/E18 CSN (Waite's choice): 0.10 %
[0.05, 0.20]. 95 % width of log CH4/H2, marginal vs fixed patterns: 1.23 vs 0.13 dex (×9.6).

**Hang-up systematic (not inside the intervals above).** Closed-source water hang-up makes inbound and
outbound ratios differ: CH4/H2O ×1.6–6.3 and CO2/H2O ×1.5–2.8 across the four flybys (pooled-library fit
medians). For E21 with INMS patterns, CH4/H2O is 0.21 % inbound and 0.07 % outbound against 0.13 % primary,
so CH4/H2 moves by roughly ×1.6 either way. No verdict changes in either direction.

Methanogenesis Gibbs energy (mapping M1, Waite-like: built to reproduce Waite's range, which it does within
3–5 kJ/mol from his Table 1 inputs, E2-C):

| Case | INMS | mixture | NIST | Frozen verdict |
|---|---|---|---|---|
| T 273–363 K, pH 8.5–11.5 (pre-registered) | −74 [−129, +7], P20 0.88 | −80 [−180, +7], P20 0.89 | −86 [−∞, +9], P20 0.90 | inconclusive (all) |
| T = 273 K, pH 8.5–11.5 | −104 [−142, −51], P20 1.00 | −108 [−191, −50], P20 1.00 | −113 [−∞, −48], P20 1.00 | robust (all) |
| T = 273 K, pH 9.5–10.5 (INMS) | −104 [−123, −84] | | | |
| T = 273 K, pH 10.5–11.5 (INMS) | −71 [−95, −47] | | | |
| M2 (Henry partitioning), T = 273 K (INMS) | 95 % upper −19.5 | | | (systematic) |

P20 = P(ΔG < −20 kJ/mol). Draws with no fitted CH4 take the limit ΔG → −∞ (A9 corrects A8.1's sign); this
moves only the lower tails. The verdicts depend on the upper tail, which is the same in the _A6 and _A9 runs.
These draws are ~31 % of NIST and fewer for the mixture, so the NIST and mixture P20 = 1.00 is inflated by them
and their 97.5th percentile is effectively a lower percentile of the CH4 > 0 draws; quote their upper bounds,
not P20. The H2 column is the OSNB fit split by library draw index, hence slightly different upper bounds;
the 5.8 % in the bottom line is all draws pooled (real_summary_A9.json).

CH4 excess (E3, frozen): abiotic upper end = 99th percentile of CH4/H2 in Affholder's H̄ + H_ab simulations
(their public code, commit 337953c, simulator reproduced exactly; AFFHOLDER_REPRO.md) = 317. P_exc = 0.000 →
**does not survive** for the pooled and H̄ variants in every library. Against H_ab alone (p99 = 0.035):
P_exc = 0.89 (INMS) / 0.62 (mixture) / 0.35 (NIST). Their observed flux box corresponds to a plume water rate of
about 360 kg/s at 55.5 mol/kg (the code comment says 200 kg/s); published rates span roughly 200–1,000 kg/s, so this
is a water-rate choice, not shown to be an error. E3b is shown with both readings (keys "affholder_6.307e11" and
"corrected_3.50e11", the latter meaning 200 kg/s at 55.5 mol/kg) and does not depend on it.

## Controls (results/controls_summary.json)
- C1 recovery (500 OSNB + 300 E14-CSN + 200 E21-CSN synthetic spectra on the real row structures, generated
  with patterns drawn from the nuisance priors): OSNB H2 coverage 0.93, bias −0.001 dex (fixed fitter; 0.91
  before A9). In CSN fits, only CH4 and CO2 coverage is informative: E21 CSN (fixed fitter) 0.90 and 0.95 (n = 200; the CSN
  controls ran 300 and 200 spectra, below the frozen 500, a deviation from FREEZE),
  bias +0.04 and +0.03 dex, width ~0.6 dex; E14 CSN (old fitter) 0.93. H2 and NH3 pass only because their
  intervals are ~10 dex wide. CSN-only CH4/H2 fails on bias (E14 −0.16, E21 −0.18 dex) and is not reported;
  the reported CH4/H2 is the spliced one (C1splice). Generator and fitter share the nuisance priors, so coverage tests calibration given those
  priors, not the priors themselves.
- C1splice (A8.3, the reported spliced CH4/H2 itself): 500 compositions, each generating both an E21 CSN and an E21
  OSNB synthetic spectrum, fitted separately and spliced exactly as the real R. With the fixed fitter (A9):
  95 % coverage 0.944, 68 % 0.684, median bias −0.045 dex, median 95 % width 1.6 dex (PASS). The first run, with
  the old fitter, failed (0.83 / 0.62); diagnosing it found the A9 bug.
- C1mix (frozen equal INMS+NIST mixture on INMS-generated spectra): fails for CH4 (bias −0.15 dex) → primary
  uses INMS patterns (A7). On the real spectra the INMS patterns fit better overall (ΔlogL +5,500 to
  +10,400 over NIST for the best of 200 random nuisance draws, every flyby; A8.2), but that margin comes mostly
  from the high-count channels (H2O, CO2, N2), not the m/z 15–17 channels that decide CH4 and NH3, so it does not
  show the INMS CH4 pattern is the better one.
- C2 null (1000 per structure; calibrate on one half, test on the other): false-detection rate ≤ 2 % except
  E21 CH3OH (2.6 %) and Ar (2.2 %).
- C2b (added, disclosed): null with 3–5 out-of-library species chosen by us → minor-detection rule fails badly
  (above). CH4/CO2/NH3 coverage under contamination 0.86/0.92/0.92.
- C3 injection: every library minor recovered at 1e-4 except C2H4 (0.4–0.5; hidden under CO/N2 at m/z 28).
- C4 reproduction: CH4 and CO2 within Waite's ranges; H2 central value 1.6 % vs 0.4–1.4 %.
- C5 scrambled (background windows fitted as plume): minor species "detected" in 3/4 flybys (fails; consistent
  with C2b, though background drift between windows contributes).
- ESD spike step (A8.4, tested, not validated): on synthetic Poisson series with the real E21 layout it removes
  0.3 points from clean data (bias −0.009 dex) and 100 % of injected large spikes. The real series loses 4 of 58,
  far in that null's tail, so the test cannot tell real spikes from model mismatch (sweep modulation is not
  modelled); "spikes kept" is the bound and is quoted in the bottom line.
- E2-C: Waite's 50–120 kJ/mol at pH 9–11 reproduced (53–125) from his Table 1 inputs.

## What is new
- An end-to-end propagation of fragmentation-pattern, sensitivity, transmission and counter-gain
  degeneracies from raw PDS counts into CH4/H2, the methanogenesis ΔG, and Affholder's model comparison.
- A joint, consistent refit of E14/E17/E18 closed-source and E21 open-source data from the raw archive.
- Archive facts not stated in the papers we read: the INMS closed-source water pattern (PDS CAL_05) puts
  0.94 % of m/z 18 at m/z 2, 17× the physical H2O→H2+ fraction (0.054 %, Song 2021), i.e. it likely includes
  wall-produced H2; the open-source mode on E21 measured only m/z 2/18/28/44 under a ±2 km/s sweep.
- Affholder 2021's abiotic models do not bound CH4/H2; their result is a flux argument.
- An incompleteness control showing closed-source minor-species detections are fragile.

## Limits (what this could and could not see)
- H2 rests on the E21 open-source pass alone (~300 counts at m/z 2 in −1 to +4 s) and on three instrument
  quantities we can only bracket with priors: the open-source water sensitivity (×/÷1.4), the sweep-averaged
  H2 transmission (0.25–1), and the open-source H2O→H2+ fraction (A4, untested: thermalised water reaching
  the open source could also make H2). Waite's ray tracing is not public.
- The OSNB CO2/H2O (0.13 %) is 2.4× below CSN CO2/H2O (0.31 %); the archive's open-source CO2 sensitivity
  (engineering-model calibration, OS/CS = 0.23 vs ~0.45 for other gases) is the likely cause. We use CSN CO2.
- Activities follow a Waite-like plume-to-ocean mapping (M1); the Henry-law alternative (M2) is less
  favourable by ~30 kJ/mol. ΔG°(T) uses constant ΔH; the neglected ΔCp term is +0.6 to +3.3 kJ/mol over
  273–363 K (A8.6), inside the ±5 kJ/mol carried.
- C1/C2 gain: our pooled empirical estimate, 5,449 ± 161, selects IPs on C1 rate and ignores dead time, so its
  error is likely underestimated; we do not rely on it, and carry G ∈ [4460, 5700] as a nuisance (A6).
- E4 (CDA phosphate/organic grain fractions): no new analysis; published values only (Postberg 2018, 2023).
- One full implementation (Poisson MLE + nuisance Monte Carlo + parametric bootstrap). An independent MCMC
  implementation (indep/, written separately) covers well on its own generator (32 spectra, pooled 95 % coverage
  0.96), but its path on the real row structure fails its own noisy check for H2, so no reported number rests on it.
- The fitter had a stall bug (A9) found by our own C1splice control; it is fixed and the real fit re-run (no
  change in any abundance). C1 E21-osnb, C1splice and C1 E21-csn were re-run with the fixed fitter; C1 E14-csn,
  C1mix, C2, C2b, C3 and C5 were not, and a stalled fit could have misplaced counts there. They support only
  negative statements (no minor-species claim, primary-library choice), which a better optimiser would not
  turn into claims we make, but their exact rates carry this caveat.

## Comparison with the independent Antigravity analysis (added after our result was frozen at bd728a2)
Their release (rpinho/enceladus-plume-inms-2026; local copy agy_swarm_1213/alien_enceladus_plume, read only
after our numbers were computed and committed). Two independent pipelines, blind to each other except
for the counter-gain point below, different code, same public archive.

**Agree**
- Closed-source CH4/H2O ≈ 0.1 % (theirs 0.105–0.19 %, median 0.121 %; ours 0.10–0.13 %).
- NH3 not detected in slow closed-source passes (theirs 0–0.13 %, Z ≤ 2.4; ours < 1.0 % at 95 %).
- The C1/C2 counter gain must be checked, not assumed: theirs 4,028–5,420 per flyby, which contains the archive
  value 4,459.6; our pooled 5,449 ± 161 does not, but its error is likely underestimated (see Limits). This point
  is **not blind**: our gain nuisance (A6) was added after the orchestrator relayed their gain warning, before
  our real-fit output was read.
- Closed-source H2 is dominated by the wall artefact; only the open-source pass can give native H2.
- The methanogenesis ΔG at 273 K is strongly negative in both (ours with the Waite-like mapping, in all three libraries).

**Differ, and why**
1. *E21 open-source H2/H2O*: theirs 0.315 % [0.15, 0.51]; ours 1.6 % [0.45, 5.8]. Re-running our open-source
   fit with their choices (closed-source sensitivities, the closed-source lab H2O→H2+ fraction 0.94 %, ±60 s
   window, spikes kept, no H2 transmission factor) gives **0.329 %**, i.e. the gap is reproduced to 5 % and is
   entirely an input choice. The decisive input is the open-source H2O→H2+ fraction: the physics value
   (0.054 %, Song 2021) gives 1.5 %; the closed-source lab value gives 0 % in Waite's −1 to +4 s window and
   0.3–1.1 % with spikes kept. We argue the closed-source lab value contains wall-made H2 that cannot occur
   in the open source (A4), but this is the single largest open question for the H2 abundance, and the
   public archive cannot settle it.
2. *CO2/H2O*: theirs 0.44–0.85 % (slow CSN, median 0.585 %); ours 0.31 % (E21 CSN), 0.38 % (E14–E18). Both
   inside Waite's 0.3–0.8 %; ours sits lower, likely from the hang-up-aware window and the ram factor (A2.3,
   A3.1). Not yet traced quantitatively.
3. *Minor species*: they report C2H2 (Z 3.4–10.6), C3H6 (Z 4.6–13.4) and blended HCN+C2H3+ detections; we claim
   none, because our out-of-library null (C2b) and background-window control (C5) make exactly these species
   fire spuriously (C3H6 87 %, C2H2 82 %, HCN 29 % false rates). Their scrambled-channel null keeps every
   generated species inside the library, so it does not test incompleteness. We recommend running C2b-style
   contamination nulls before any minor-species claim.
4. *ΔG at high temperature*: they find ΔG ≤ −93 kJ/mol even at 373 K, pH 11; our pre-registered 273–363 K range
   is inconclusive. The difference is the activity mapping: theirs sets dissolved molalities from plume mole
   fractions (×55.5 mol/kg, or ×0.03 Henry factor; m_H2 ≈ 5 mmol/kg), ours uses Waite's convention
   (CO2(aq) from 0.03 molal DIC speciation, other gases scaled by plume ratios; m_H2 ~ 1e-6–1e-4 molal), which
   reproduces Waite's published 50–120 kJ/mol. With their mapping our posteriors also give robust ΔG at all T.
   Which mapping is physical is the second large open question (dissolved H2 in the ocean is not measured).

**Net**: the independent analyses agree where the data decide (CH4, NH3 limit, gain, wall H2) and disagree
only where an instrument or ocean quantity outside the archive must be assumed. That is itself the main result:
the H2-based habitability numbers rest on assumptions, not on the counts.
