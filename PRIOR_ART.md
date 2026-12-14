# Prior art: Enceladus plume H2, CH4 and the methanogenesis argument

Compiled 2026-12-13. Every number names its source and how it was read:

- **[FULL]** read in the full text (paper, accepted preprint, or official report that reproduces a table).
- **[ABS]** read in the abstract only.
- **[REPO]** read from a public data/code repository file.
- **[DERIVED]** our own arithmetic from numbers listed here (shown so it can be checked).
- **UNVERIFIED** not checked against a primary source.

Paywalled items read only as abstracts: Affholder 2021 main text, Waite 2009, Postberg 2009/2011/2018, Hsu 2015, Taubner 2018 (abstract plus figure captions where noted). The Waite 2017 supplementary materials (Science, aai8703) were NOT accessible (paywall; the SwRI support site https://pubdata.space.swri.edu/projects/type/5/6, which says it hosts data and code for the E21 background analysis, timed out on 2026-12-13).

---

## 1. Waite et al. 2017, Science 356:155-159, doi:10.1126/science.aai8703 [FULL main text; supplement UNVERIFIED]

No arXiv version. Main text read from a PDF copy (Univ. Chicago SSEH host), marked "Corrected 1 June 2017. See Erratum"; erratum content UNVERIFIED.

**Flyby and mode.** E21, 2015-301 (28 Oct 2015), closest approach 49 km, relative speed 8.5 km/s, nearly perpendicular to the tiger stripes. INMS alternated Closed Source Neutral (CSN) and Open Source Neutral Beaming (OSNB). OSNB "has only 0.25% of the sensitivity of CSN mode" but ionizes the beam without wall contact. The OSNB velocity filter was swept in sawtooth scans of ±2 km/s (fig. S9). [FULL, main text p.1]

**Why OSNB.** CSN thermalizes gas in a titanium antechamber, where H2 is produced from water-titanium interactions (citing Waite 2009). [FULL p.1]

**OSNB background treatment** [FULL p.1-2, details in suppl. section 1, UNVERIFIED]:
- Main background: leakage of thermalized background H2O from the rest of the instrument into the open source (fig. S4; Teolis et al. 2015 SSR 190:47).
- Others: thermal leakage of H2 into the open source, dissociative ionization of the incoming H2O beam, detector radiation noise, ion leakage from the closed source through the quadrupole switching lens.
- Quantified by applying literature calibrations and engineering-model lab experiments to the observed OSNB mass 18 counts and the CSN mass 2 and 18 counts.
- Background-subtracted mass-2 counts <=10 per IP fit a normal distribution: mean 2.6, SD 3.8 counts (Fig. 3); Shapiro-Wilk W = 0.97, P = 0.20.
- Generalized ESD outlier test (alpha = 5%, up to 10 outliers) over -1 s to +4 s from closest approach: 8 outliers (test statistic 3.4 > critical 3.2), i.e. the spikes >10 counts. **Spikes were excluded from H2/H2O, yet "constitute approximately half of the observed mass 2 counts."**
- H2/H2O from OSNB data -1 s to +4 s, convolving ray-traced OSNB velocity/angular response (suppl. 2.2) with a tiger-stripe source model (suppl. 2.3). Isotropic vs collisionless outflow: "The data do not indicate a clear preference" (fig. S12); isotropic chosen on mean-free-path grounds (~10 km).

**Table 1 (volume mixing ratios, %)** [FULL]. H2 from E21 OSNB; CO2, CH4, NH3 "derived from the average of the E14, E17, and E18 encounters", stated consistent with E21 CSN (table S2, UNVERIFIED):

| Species | Mixing ratio (%) |
|---|---|
| H2O | 96 to 99 |
| CO2 | 0.3 to 0.8 |
| CH4 | 0.1 to 0.3 |
| NH3 | 0.4 to 1.3 |
| H2 | 0.4 to 1.4 |

Ratios stated in the text [FULL]: H2/(CH4+CO2) ≈ 0.4 to 3.5; H2/CH4 ≈ 1 to 14; H2/H2O ~1e-2; nominal CH4/CO2 = 0.4 (Fig. 4 caption). [DERIVED from Table 1]: CO2/H2 = 0.3/1.4 to 0.8/0.4 = 0.21 to 2.0; CH4/H2 = 0.071 to 0.75. H2 release rate 1e9 to 5e9 mol/yr for ~200 kg/s water vapor (Hansen 2011). He/H2 < 0.015 in plume; 36Ar, CO, N2 not detected (table S4, UNVERIFIED).

**Fragmentation-pattern treatment.** The main text gives no deconvolution details for the CSN species; it points to suppl. sections 2.4 and 3.2 (UNVERIFIED). Peter et al. 2024 SI says the Waite 2017 supplement argues that the mass-16 residual after fitting H2O, CH4 and CO2 alone requires NH3 (NH3/H2O ~0.01 from that residual). [FULL, Peter SI p.7]

**Methanogenesis affinity** (CO2(aq) + 4H2(aq) -> CH4(aq) + 2H2O(l)) [FULL, p.4 and Fig. 4]:
- Ocean concentrations from plume ratios via a carbonate-equilibrium model (suppl. 5.1, 5.2); called "apparent affinities".
- Conditions: 273 K, 1 bar; CH4/CO2 = 0.4, chlorinity 0.1 molal, total dissolved carbonate 0.03 molal.
- Affinity positive unless pH > 12. For pH ~9 to ~11: **~50 to 120 kJ (mol CH4)^-1**. Parameter ranges add ~10 kJ/mol uncertainty.
- Ocean H2 ~1e-7 to 1e-4 mol/kg (table S11, UNVERIFIED).
- Supplementary fitting method: UNVERIFIED (supplement not obtained).

## 2. Earlier INMS composition (numbers only)

**Waite et al. 2009, Nature 460:487, doi:10.1038/nature08153 (E5, ~17-18 km/s).** Table 1 as reproduced in the Cassini Final Mission Report 2019, Vol. 1, INMS chapter, Table INMS-3 [FULL report; Nature paper ABS]: H2O 0.90±0.01; CO2 0.053±0.001; CO (0.044); H2 (0.39); NH3 (8.2±0.2)e-3; CH4 (9.1±0.5)e-3; 40Ar (3.1±0.3)e-4; H2CO (3.1±1)e-3; CH3OH (1.5±0.6)e-4; H2S (2.1±1)e-5; C2H2 (3.3±2)e-3; C3H6 (1.4±0.3)e-3; C6H6 (8.1±1)e-5; N2 <0.011; HCN <7.4e-3; C2H4 <0.012; C2H6 <1.7e-3. CO and H2 in parentheses are folded into the CO2 and H2O values.

The same report says: mass44/mass28 and mass18/mass2 fall with flyby speed, implying that H2 and CO come from H2O and CO2 dissociating on the antechamber walls; **"40–80% of the signal in mass channel 28 is due to CO produced in this way"**; the residual 28 is N2 and/or C2H4, with HCN or C2H3 at 27, and "Neither scenario can be given preference". The H2 mechanism is Ti vapor from grain impacts reacting with water (Walker et al. 2015, Procedia Eng. 103:628, doi:10.1016/j.proeng.2015.04.081). D/H in water 2.9 (+1.5/-0.7)e-4. [FULL report]

Waite 2006 Science 311:1419 (E2) and E3 values: not read; UNVERIFIED. Peter 2024 quotes HCN upper limits of <0.5% (E2) and <0.58%, <0.74% (E3, E5). [FULL Peter p.5]

**Bouquet et al. 2015, GRL 42:1334, doi:10.1002/2014GL063013** [ABS via press/review]: a statistical-thermodynamic clathrate model with plume-like ocean volatiles. Clathrate conditions are met except above ~20 km depth. Multiple-guest clathrates deplete CH4 in the ocean, so the plume CH4 needs clathrate dissociation in the vents or an extra source (e.g. hydrothermal). Mousis et al. 2015 review (Astrobiology; archimer PDF) [FULL]: CH4 D/H would be 4.7e-5 to 1.5e-4 if primordial vs 2.1e-4 to 4.5e-4 if from serpentinization (from Mousis 2009d). No CH4/H2 value from Bouquet read.

**Magee & Waite 2017, LPSC 48, abstract 2974** [FULL abstract]: summed spectrum per flyby; E14/E17/E18 (~7.5 km/s) combined; "Further refinements on some species were determined by open source measurements during the E21 flyby"; candidate pool of "nearly 200" reference spectra; "masses of interest" matched within 1 sigma ("generally ± 30%"). A species counts as "potential" if it supplies >=10% of the signal at one mass of interest. Major (>0.1%, unambiguous): H2O, CO2, CH4, NH3, H2. Moderate ambiguity (<0.2%, >100 ppm): CO, N2, C2H2, HCN, C2H4, CH2O, C2H6, NO. Final Report Table INMS-4 reproduces the longer tiered list. This is a combinatorial match, not a statistical posterior.

**Velocity dependence of CSN H2** (key for section 8c):
- Waite et al. EGU2013-12063 [FULL abstract]: faster flybys show more H2/H2O and more organics, traced to ice grains and organics hitting the Ti aperture.
- Waite & Glein EGU2016-18052 [FULL abstract]: in CSN, "up to ∼15% H2 was still detected consistently during the slowest flybys"; at the time it was unclear whether this was native.
- Bouquet et al. 2016, Enceladus & Icy Moons conf., abstract 3014 [FULL abstract]: ~15% H2 at 7.5 km/s, up to 40% at high velocity. Grain impacts expose fresh Ti, which reacts with water. Above 16 km/s impacts make Ti vapor; at slow speeds they make solid fragments. Grains alone overproduce H2 in their model, but "the excess can however be explained by the uncertainty on the ice grains population". The background and plume H2 have different time profiles, and big spikes come from ~2 µm grains. Planned work (fit residual post-plume H2, then the plume H2) was never published as a paper as far as we found.

## 3. CDA ice-grain results

- **Postberg et al. 2009, Nature 459:1098, doi:10.1038/nature08046** [ABS]: Na-salt-rich E-ring grains, ~0.5-2% by mass; "basic pH". Specific pH value: UNVERIFIED.
- **Postberg et al. 2011, Nature 474:620, doi:10.1038/nature10175** [ABS]: salt-rich grains carry >99% of the ejected solid mass flux, depleted in the E-ring population; organic-bearing grains more common in dense plume regions.
- **Postberg et al. 2018, Nature 558 (pages UNVERIFIED), doi:10.1038/s41586-018-0246-4** [ABS]: grains with macromolecular organics >200 u; proposed thin organic film on the water table. Its Fig. 10 (INMS grain-spike spectrum, E14/E17/E18), as reproduced in the Final Report [FULL report]: C2H4 < ~6% of 28 u, N2 < ~10%, CO dominant at 28 u; C2H3N indicated. Peter 2024's slow-flyby spectrum is "adapted from ref. [12]" = Postberg 2018.
- **Khawaja et al. 2019, MNRAS 489:5231, doi:10.1093/mnras/stz2280** [ABS]: low-mass N-bearing (amines: (di)methylamine and/or ethylamine), O-bearing (carbonyls: acetic acid and/or acetaldehyde) and aromatic compounds; concentrations "may reach tens of mmol levels". Page numbers UNVERIFIED.
- **Khawaja et al. 2025, Nat. Astron., doi:10.1038/s41550-025-02655-y** [ABS]: fresh E5 plume grains at ~18 km/s; aliphatic, (hetero)cyclic ester/alkenes, ethers/ethyl, tentative N- and O-bearing.
- **Postberg et al. 2023, Nature 618:489, doi:10.1038/s41586-023-05987-9** [FULL, open access]: 345 Type-3 (salt-rich) spectra surveyed; 9 phosphate-bearing (2.6 ± 0.9% by number). The other 336 have [ΣPO4] < 5 µM. Ocean **ΣPO4 = 0.8-21 mM**, "at least 100-fold" Earth seawater; lower limit >0.3 mM even without the selection correction. Uses ΣCO2 0.04-0.20 M and pH 9.0-10.5 from the literature. Earlier average Type-3 salt 0.5-2.0 wt% (~0.07-0.30 M) from 107 co-added spectra. Page numbers UNVERIFIED.
- **Hsu et al. 2015, Nature 519:207, doi:10.1038/nature14262** [ABS]: SiO2 nanoparticles of 2-8 nm radius imply hydrothermal reactions at >90 °C. Transport from a seafloor at least 40 km deep.

## 4. Affholder et al. 2021, Nat. Astron. 5:805-814, doi:10.1038/s41550-021-01372-6

Read: abstract and all figure/Extended Data captions from nature.com [ABS+captions]; repository https://gitlab.com/antonin.affholder/enceladus_bayesian_methanogenesis [REPO]. Main text and Methods paywalled; the HAL copy (hal-03384808) sits behind a bot wall we did not bypass. Author Correction 2024, Nat. Astron. 8:1066, doi:10.1038/s41550-024-02318-4: equation 17 superscript "0.16" was missing and "2" read "2.16" [FULL correction notice].

- **Setup** [captions]: observables x0 = (ΦH2, ΦCH4 in mol/yr, H2:CH4). Internal parameters θ = hydrothermal-fluid and ocean composition plus fluid temperature. Models: uninhabitable (H̄), abiotic-habitable (H_ab), biotic (B), with a hydrogenotrophic-methanogen population model. Likelihood = integral of a KDE of simulated samples over the observation interval (ED Fig. 5). ABC with random forests in scikit-learn (ED Fig. 8). Tested with P(B|H) = 0.5 and 0.05, and with a "higher methane" variant allowing a much larger abiotic [CH4] in the hydrothermal fluid (ED Figs. 5-7).
- **Observation intervals** [REPO, data/observations/observations.csv]: H2:CH4 = 1.333 to 14.0; ΦH2 = 2.52288e9 to 8.83008e9 mol/yr; ΦCH4 = 6.3072e8 to 1.89216e9 mol/yr. [DERIVED]: the H2:CH4 bounds equal 0.4/0.3 and 1.4/0.1, i.e. Waite 2017 Table 1. Each flux bound equals the Waite ratio × 6.307e11 mol H2O/yr (2.0e4 mol/s, ~360 kg/s), versus the ~200 kg/s Waite used for 1-5e9. Their exact water-rate source is UNVERIFIED. plume_data.csv also lists ratio ranges 0.667-4.667, 1.333-14 and 0.444-3.5; the third equals Waite's H2/(CH4+CO2).
- **Inputs are the Waite 2017 ranges only**, treated as intervals (the follow-up's figures show "Uniform" and "Truncated normal" plume-uncertainty models). No spectral-level uncertainty enters.
- **Conclusions** [ABS]: the observed rates "cannot be explained solely by the abiotic alteration of the rocky core by serpentinization", are compatible with habitable conditions for methanogens, and score highest under methanogenesis "assuming that the probability of life emerging is high enough". With a low probability of emergence, the data fit habitable but uninhabited vents with unknown CH4 sources (e.g. primordial).
- **Posterior numbers**: press and astrobites summaries say methanogenesis is favored when the prior P(B|H) exceeds ~0.35. That threshold was NOT read in the paper: UNVERIFIED. Likelihood values below 1e-4 are labeled "≈ 0" in ED Fig. 5 [captions].
- **Follow-ups.** Nasreldine, Affholder, Molares Moncayo, Ferrière, Guyot, arXiv:2610.13434 (Oct 2026, preprint) [FULL text skimmed]: glycine-fermentation plus methanogen communities reproduce both Cassini flux intervals under limited serpentinization. ABC-RF favors acetoclastic-methanogen assemblages. They adopt ΦH2 ≈ (1.2-7.4)e9 mol/yr (citing Waite 2017 and refs 7, 8). Comparison stays at the flux level, like Affholder 2021. Radiolytic oxidants (Ray 2021) could oxidize 0.5-2.6% of the CH4 flux. Proposed tests: acetate, ammonium, CH4 carbon isotopes. Affholder Goldschmidt 2021 abstract (doi:10.7185/gold2021.5049): not read.

## 5. Peter, Nordheim & Hand 2024, Nat. Astron. 8:164, doi:10.1038/s41550-023-02160-0; arXiv:2301.05259 v2 (6 Aug 2023) [FULL arXiv v2 + journal SI]

- **Data**: only the averaged CSN slow-flyby (E14, E17, E18; <7.5 km/s) spectrum, "identical to that presented in ref. [12]" (Postberg 2018). E21 not used. Masses 12-47 shown. **Masses 1 and 2 excluded; H2 fixed at 0.9%** (Waite 2017), so the paper is "agnostic to the presence of H2". Methods: "∼98% of the total signal at 1 and 2 u" in CSN is H2 plus H2O (citing Waite 2017).
- **Errors**: Gaussian per channel, 2σ width from the inter-flyby range. Poisson where inter-flyby spread is smaller. Mass 18 is the normalization anchor, so 17-20 u have artificially low variability. Noise floor ~2 counts above 46 u.
- **Library**: 50 species, 70 eV spectra. INMS Refurbished Engineering Unit (REU) spectra from the PDS calibration file used when available, otherwise NIST. Sensitivities from Cui 2009, Magee 2009 and Miller 2020, else Fitch & Sauter cross sections with 30% uncertainty. Ram factor and conversion follow Teolis 2015. **Cracking patterns are fixed; their uncertainty is not propagated** (only sensitivity uncertainty).
- **Method**: non-negative linear regression on cracking patterns; AICc model selection. H2O, CO2, CH4 forced into every model. Exhaustive search to d = 15: ~7.7e10 models. Optimum d = 10-15, peak at d = 13. 26,332 models with λ > 1/e^3 kept; Akaike-weight model averaging with unconditional SE (inter- plus intra-model). No MCMC; information-theoretic, not Bayesian.
- **Table 1 mixing ratios (%, mean ± SE, scaled for H2 = 0.9%)**: H2O 95.9±0.3; CO2 0.45±0.04; CO 0.72±0.07 ("vast majority" impact fragmentation); CH4 0.11±0.02; NH3 1.8±0.1; HCN 0.11±0.02; C2H2 0.023±0.005 (P = 0.92); C3H6 0.004±0.002 (P = 0.87); C2H6 0.013±0.010 (P = 0.70). Upper limits: alcohols <0.02 (P = 0.82; CH3OH <0.005), O2 <0.008 (P = 0.64), 40Ar <0.004, 43-u fragments <0.01, H2S <0.003 (P = 0.37), PH3 <0.002.
- **Degeneracy notes**: NH3 is higher than Waite's and leaves a large negative residual at 16 u. Masses 17-18 are underweighted in the error model and could inflate NH3; NH3 chemisorption on the antechamber could add signal. NH3-CH4 cracking-pattern correlation ρ = 0.47 (SI). The mass-16 residual alone gives NH3/H2O ~0.01 (~1330 counts). Frequentist t-tests with the whole library: only H2O, NH3 and CO2 are significant (SI Table 2). CO is in all high-likelihood models, and fixing CO at 28 u is what forces HCN at 27 u.
- **Free energy**: none computed. Qualitative only: O2 and partly oxidized organics would open exergonic pathways beyond methanogenesis.
- [DERIVED]: CH4/H2 = 0.11/0.9 = 0.12 and CO2/H2 = 0.5, but H2 is an input, not a fit.
- Code "available upon request".

## 6. Other numbers

- **Glein, Baross & Waite 2015, GCA 162:202, doi:10.1016/j.gca.2015.04.017, arXiv:1502.01946** [ABS]: Na-Cl-CO3 ocean, pH ~11-12, attributed to serpentinization.
- **Glein & Waite 2020, GRL, doi:10.1029/2019GL085885**: not read; UNVERIFIED.
- **Glein, Postberg & Vance 2018**, in *Enceladus and the Icy Moons of Saturn*, doi:10.2458/azu_uapress_9780816537075-ch003: not read.
- **Fifer, Catling & Toner 2022, PSJ, doi:10.3847/PSJ/ac7a9f** [ABS]: with gas-exsolution fractionation, pH 7.95-9.05, dissolved gases ~1e-5 to 1e-3 molal, NH4+ 1e-2 to 1e-1 molal; enough CO2 and H2 for hydrogenotrophic methanogens.
- **Glein & Truong 2025, Icarus, doi:10.1016/j.icarus.2025.116717, arXiv:2506.20937** [ABS]: HPO4/PO4 ratio gives pH 10.1-11.6, best ~10.6. ~83% of water vapor is removed as ice during transport through the tiger stripes. That fractionation changes X/H2O ratios but not, to first order, ratios between volatiles like CH4/H2 [our inference].
- **Hao et al. 2022, PNAS 119:e2201388119, doi:10.1073/pnas.2201388119** [ABS]: total dissolved P 1e-7 to 1e-2 mol/kg, mostly orthophosphate; mmol/kg reachable within 1e5 yr.
- **Ray et al. 2021, Icarus 364:114248, doi:10.1016/j.icarus.2020.114248, arXiv:2012.08582** [ABS]: radiolytic O2 and H2O2 under three ocean-redox cases; many aerobic and anaerobic metabolisms clear the ATP free-energy threshold. No numbers read.
- **Taubner et al. 2018, Nat. Commun. 9:748, doi:10.1038/s41467-018-02876-y** [ABS]: *M. okinawensis* makes CH4 under Enceladus-like conditions; up to 72% CO2-to-CH4 conversion at 50 bar. Article number UNVERIFIED.
- **Helmbrecht et al. 2026, Sci. Adv., doi:10.1126/sciadv.aei0167** [ABS]: *M. okinawensis* grows to pH 11 on H2 from simulated Enceladus water-rock reactions by upregulating the reductive acetyl-CoA pathway.
- **"Higgins et al. 2021 (abiotic methane from serpentinization)"**: the only match found is Higgins, Glein & Cockell 2021, JGR Planets, doi:10.1029/2021JE006951, "Instantaneous habitable windows in the parameter space of Enceladus' ocean". Not read; any claim about abiotic CH4 in it is UNVERIFIED.
- **"Kempf/Postberg H2 production"**: no matching paper identified; UNVERIFIED.
- **Searches for 2025-2026 INMS re-analyses** of CH4/H2 or of the E21 H2 background (arXiv, ADS-style queries, 2026-12-13): none found. The 2025-2026 items above (Khawaja 2025, Glein & Truong 2025, Helmbrecht 2026, Nasreldine 2026) all take the INMS H2/CH4 values as given.

## 7. Instrument, calibration and data sources

- **Waite et al. 2004, Space Sci. Rev. 114:113-231**, INMS instrument paper (citation from Waite 2017 ref. 18 and Peter ref. 72; DOI not checked).
- **Teolis et al. 2015, SSR 190:47-84**, revised INMS sensitivity model (ram enhancement, background pathways). Used by Waite 2017 and Peter 2024.
- **Teolis, Perry, Magee, Westlake & Waite 2010b, JGR 115:A09222**: ice-grain detection in INMS. Per the Final Report [FULL report], CSN H2O adsorbs on the inlet walls with delays of "tens of seconds to hours", so CSN H2O does not track local density. Volatiles respond within ~34 ms. Grains cause single-IP spikes (2-3 ms residence).
- **Cui et al. 2009, Icarus 200:581** (Titan, singular-value decomposition fitting) and **Magee et al. 2009, PSS 57:1895** (Titan fit statistics): the Titan-era deconvolution methods.
- **Jaramillo-Botero et al. 2012, PRL 109:213201**: hypervelocity molecule impacts on the Ti antechamber (reactive MD). Walker et al. 2015: Ti vaporization threshold.
- **PDS INMS data (PPI node)**: CO-S-INMS-3-L1A-U-V1.0 and CO-S-INMS-3-L1A-U-V2.0 (V2 = corrected "V6" products, 2004-183 to 2017-258), plus CO-S-INMS-2-PKT-U-V1.0, under https://pds-ppi.igpp.ucla.edu/data/. Volume COINMS_3XXX. Docs include INST_PAPER, TITAN_NEUTRALS_UG and VOLSIS. [checked directory listings 2026-12-13]
- **INMS calibration/fragmentation table**: CALIB/2004001_CAL_01.CSV (identical in V1.0 and V2.0) [REPO, inspected]. 81 rows giving per-gas source (CS/OS), electron energy (70 and 25 eV), unit (FM flight model, EM, XEM, NT = NIST), sensitivity, and up to 30 (mass, fraction) peaks. 24 species: Ar, C2H2, C2H4, C2H6, C2N2, C3H4, C3H8, C3HN, C4H2, C6H6, CH4, CO, CO2, H2, HCN, He, Kr, N2, Ne, O2 plus isotopologues. **No H2O and no NH3 entries.** Examples (CS, 70 eV, FM): CH4 15/16 = 0.723, 14/16 = 0.0565; CO2 28/44 = 0.0462, 16/44 = 0.0439; C2H4 27/28 = 0.541, 26/28 = 0.456; N2 14/28 = 0.025; H2 1/2 = 5.54e-3. Peter cites the REU spectra at doi:10.17189/1519605.
- **CDA data**: PDS Small Bodies Node dust subnode, data set CO-D-CDA-3/4/5-DUST-V1.0, volumes COCDA_0001 onward at https://sbnarchive.psi.edu/pds3/cassini/cda/ (VOLDESC checked). The SIS lists a CDASPECTRA table. Whether the Type-3 phosphate and organic spectra are all in PDS: UNVERIFIED.

---

## 8. What would be new for us

**(a) Has anyone propagated the full fragmentation-pattern degeneracy into CH4/H2, the methanogenesis affinity, and Affholder's CH4-excess test? No, as far as we found.**
- Peter 2024 is the only statistical treatment of species degeneracy. It propagates model-selection ambiguity into mixing-ratio SEs, but:
  - cracking patterns are fixed (no pattern uncertainty, no CSN wall-modified patterns);
  - masses 1-2 are excluded and H2 is fixed at 0.9%;
  - it stops at mixing ratios, with no CH4/H2, no affinity and no flux test.
- Its results already show the 15-17 u problem is live: NH3 1.8±0.1% vs Waite 0.4-1.3%, a large negative residual at 16 u, and CH4 0.11±0.02% at the bottom of Waite's 0.1-0.3%.
- At 28 u, CO = 0.72% (mostly wall fragmentation) vs Waite 2009's 40-80% wall-CO share at E5.
- Waite 2017's affinity (50-120 kJ/mol, ±~10 kJ/mol) uses Table 1 ranges and environmental parameters only.
- Affholder 2021 and Nasreldine 2026 use the Waite intervals as given; their ΦH2/ΦCH4 windows (2.5-8.8e9 / 0.63-1.9e9 mol/yr, repo) are scaled Waite ranges.
- A posterior over (species, cracking-pattern perturbations, sensitivities, wall terms), pushed through to CH4/H2, apparent affinity and the Affholder likelihoods, would be new.

**(b) Has anyone refit E14/E17/E18 closed-source data and E21 consistently? No published joint fit found.**
- Waite 2017 Table 1 splices E21 OSNB H2 onto E14/E17/E18-average CSN CO2/CH4/NH3, with consistency to E21 CSN asserted in table S2 (not obtained).
- Magee & Waite 2017 says E21 open-source data "further refined" some species, but at abstract level, with a ±30% match criterion and no likelihood.
- Peter 2024 uses only the averaged slow-flyby spectrum adapted from Postberg 2018, not raw L1A, and no E21.
- So no study fits raw PDS L1A counts from all four flybys in both modes with one shared composition and per-mode instrument terms. The raw data (CO-S-INMS-3-L1A-U-V2.0) are public; the H2O and NH3 cracking patterns are not in the PDS calibration table and must come from NIST or REU data.

**(c) Is INMS CH4/H2 sensitive to the H2 wall-production correction? Almost certainly yes, and nobody has quantified it.**
- In CSN, mass 2 is dominated by Ti-water chemistry: ~15% "H2" at 7.5 km/s and up to 40% at high speed (EGU2016; Bouquet 2016), against 0.4-1.4% native from OSNB. A CSN-only H2 would push CH4/H2 down by ~10x [DERIVED from 0.1-0.3 / 15].
- Even in OSNB, H2 depends on several choices, all unquantified in the main text:
  - background subtraction (thermalized H2O leakage dominant);
  - dropping the 8 spikes, which are ~half of the mass-2 counts, so keeping them would roughly double raw H2 counts [our inference];
  - the isotropic-vs-collisionless outflow model, which the data do not distinguish.
- The CH4 that H2 is compared to comes from a different mode and different flybys, normalized to CSN H2O at mass 18. CSN H2O lags by seconds to hours from wall adsorption (Teolis 2010b), while OSNB H2/H2O uses OSNB H2O.
- Bouquet 2016's grain-Ti model was meant to separate native from wall H2 in the slow-flyby CSN data. We found no follow-up paper.
- Concrete new work:
  1. a forward model of OSNB background plus spikes with uncertainty, giving a posterior on H2/H2O;
  2. a CSN mass-2 model (grain-flux-driven Ti term plus native H2) fit jointly with the OSNB data;
  3. the induced spread in CH4/H2 and in Affholder's ΦH2 and H2:CH4 windows, which shifts the abiotic-vs-biotic likelihoods.
