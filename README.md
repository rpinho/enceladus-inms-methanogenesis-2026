# What do the public Cassini INMS plume data say about methanogenesis at Enceladus?

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25191905.svg)](https://doi.org/10.5281/zenodo.25191905)

The question: using only the public Cassini INMS archive, how well do the Enceladus plume measurements pin down
H2, CH4 and CO2, the energy available to methanogens, and the claim that the plume has more CH4 than abiotic
serpentinization explains (Waite et al. 2017, Affholder et al. 2021)?

We refit the raw INMS counts from the PDS (dataset CO-S-INMS-3-L1A-U-V2.0, https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V2.0/) for the E14, E17 and E18 closed-source
passes and the E21 open-source pass. Fragmentation patterns, sensitivities, transmission and the counter gain are
all free within priors, so their degeneracies end up in the intervals. `FREEZE.md` fixed the estimands, controls
and thresholds before any count was opened. Changes are listed in `FREEZE_AMENDMENTS.md` (A1–A7 before the outputs
they affect, A8–A9 after the referee).

## What we found

**The energy verdict we pre-registered is inconclusive.**
- Over 273–363 K the methanogenesis Gibbs energy is −74 kJ/mol (95%: −129 to +7), P(ΔG < −20 kJ/mol) = 0.88.
- At 273 K, with a Waite-like activity mapping (it reproduces Waite's 50–120 kJ/mol from his inputs), it is −104
  (−142 to −51). The upper bound stays below −48 for all three fragmentation libraries we tried.
- With Henry-law partitioning instead, the 273 K upper bound is −19.5. Which mapping is right depends on dissolved
  H2 in the ocean, which nobody has measured.

**H2, and with it CH4/H2, is uncertain by about a factor of 10, and it rests on one assumption.**
- H2/H2O = 1.6% (0.45–5.8%) from the E21 open-source pass; 2.9% (0.8–9.7%) if four flagged m/z 2 points are kept.
- This assumes the open-source H2O→H2+ fraction is the physical one (0.054%, Song 2021). With the archive's
  closed-source lab value (0.94%, which we think includes H2 made on the chamber walls) it is 0.06% (0–2.1%).
  The archive can't settle this.
- CH4/H2O = 0.13% (0.06–0.23%), CO2/H2O = 0.31% (0.16–0.57%), CH4/H2 = 0.084 (0.020–0.35).
- With the fragmentation patterns fixed, the CH4/H2 interval would be 9.6 times narrower.

**Affholder et al. 2021's model has no abiotic CH4/H2 ceiling for the data to exceed.**
- Their abiotic simulations reach CH4/H2 of about 300–440 at the 99th percentile, so the frozen test can't pass.
- Their preference for biology comes from the absolute CH4 flux against a prior cap on vent CH4. With our
  posteriors that holds with the instrument's own patterns, and drops to 0.6 (mixture) or 0.3 (NIST patterns) at a
  low prior on the emergence of life. This part was added after the freeze and is illustrative.

**No minor-species detections.** When we add a few species that are not in the fitting library, the detection rule
fires 23–87% of the time on HCN, C2H2, C3H6, C3H8, CH3OH, H2CO and Ar. It also fires on background-only windows in 3
of 4 flybys. We claim none of them.

**NH3 is not identifiable** from the closed-source spectra under realistic water fragmentation uncertainty: below
1.0% (95%) with the INMS patterns, while NIST patterns alone would "detect" 5%.

## What this is and isn't

- **It is not peer-reviewed.** An AI referee checked it in a clean room in two rounds: REVISE, then MINOR REVISION,
  with no fatal issues. Its reports are in `referee/`.
- Nothing here is evidence for or against life at Enceladus. It says how much the public INMS counts constrain.
- One thing we did not reproduce: the instrument team's ray tracing for the open-source mode is not public.
- The C2b, C3 and C5 control rates came from the fitter before the A9 fix (`RESULTS.md`, Limits).
- The CDA ice-grain results (phosphates, organics) are the published values (Postberg 2018, 2023); we did no new
  analysis of them.

## Comparison with an independent analysis

An independent pipeline built on the same archive (rpinho/enceladus-plume-inms-2026) agrees on CH4/H2O near 0.1%, on
no NH3 in the slow closed-source passes, and that the counter gain has to be checked. It differs on open-source H2
(0.32% vs our 1.6%). Rerunning our fit with their input choices gives 0.33%, so the gap comes from inputs, mainly the
H2O→H2+ fraction. It also differs on minor species: they report C2H2 and C3H6, which our contamination controls make
fire spuriously. Details are in `RESULTS.md`.

## Files

- `RESULTS.md`: the full write-up, with every number, the controls and the limits.
- `FREEZE.md`: the plan. `FREEZE_AMENDMENTS.md`: A1–A9, each with its reason and timing.
- `PRIOR_ART.md`: Waite 2017, Postberg 2018/2023, Affholder 2021, Peter 2024 and what this adds.
- `AFFHOLDER_REPRO.md`: our run of Affholder et al.'s public code. `src_affholder/`: the scripts, with their MIT
  notice. `data/affholder_samples/`: our simulation draws.
- `src/`: the fitter, controls and thermodynamics. `tests/`: unit tests. `indep/`: a second, MCMC implementation,
  not used for any number (its real-row path fails its own H2 check).
- `results/`: posterior draws, summaries and control outputs. `referee/`: the referee reports.
- `fetch_data.sh`: downloads the PDS files (~0.9 GB) and checks their SHA-256. `run_all.sh`: the full rerun.

## Reproduce

```bash
./run_all.sh
```

A clean clone starting from the raw PDS files reproduced the posterior files of the pre-A9 run byte for byte; the A9 rerun changed none of the primary numbers.

## Credits

The Cassini INMS team and the PDS Planetary Plasma Interactions node for the data and calibration tables.
Waite et al. (2017), Affholder et al. (2021, code under MIT license), Peter et al. (2024) and Postberg et al.
(2018, 2023) for the measurements and models this builds on.

AI agents (Claude) did the analysis; I directed it.

License: CC-BY-4.0 (text and results); code under the same terms unless noted.
