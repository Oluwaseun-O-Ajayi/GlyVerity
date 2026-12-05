# Phase 1: go/no-go (interim, 2026-11-14)

## Recommendation: CONDITIONAL GO

Proceed to Phase 2, with the gap statement narrowed and three conditions checked before
Dec 1.

## Evidence for going ahead

1. The community names the problem. Dagstuhl 25351 (doi:10.4230/DagRep.15.8.46) states that
   glycan identification "often lacks robust FDR control" and asks for composition-level FDR,
   GlyTouCan IDs and explicit structural specificity.
2. Reporting standards now ask for what GlyVerity Report produces. MIRAGE MS v1.0 (2025;
   doi:10.1016/j.mcpro.2025.101473) asks for GlyTouCan IDs and search-space details.
3. The newest MS1 composition tool, GlycoGenius (Nat. Commun. 2025), filters on fixed score
   thresholds with no decoys or q-values described, and does not address in-source fragments or
   label side-products.
4. No tool checked models label side-product or label-solvent adduct series. Your GPST000788
   data contain such a series (ProA plus acetonitrile, +260.2001 Da, which matches
   219.1735 + 41.0265 to four decimals in `tests/test_chemistry.py`).

## Evidence that weakens the original case

1. Decoys for glycan compositions are not new. GlycReSoft (2012) used randomized elemental
   compositions to estimate FDR at MS1; GlycoNote, GlycanDIA Finder and GlycomicsAT use decoys at
   MS2. "First FDR for glycomics" cannot be claimed.
2. The khipu result was misstated in the brief. In metabolomics, in-source fragments are under
   10% of features; most abundant features are isotopologue and adduct patterns of real
   compounds. The census framing still works, but the expected answer for glycomics is open and
   may be "fewer artifacts than feared".
3. Fluorescence-paired public raw data may be scarce. Only one candidate (GPST000246) has been
   seen so far besides your Zenodo set, and its MS mode is unconfirmed. If fewer than about five
   independent paired sets exist, the "decade census validated against fluorescence" design
   must change (see conditions).
4. Your own dataset is embargoed to 2027-11-14, after the planned submission.

## Refined gap statement

"Released-glycan LC-MS tools assign compositions after limited or no grouping of related ions,
and where error rates are estimated, the decoys have not been tested for calibration against an
independent reference. GlyVerity first explains features that arise from isotopes, adducts,
in-source fragments and reducing-end label side-products, then assigns the remaining features
with composition-level q-values whose calibration is checked against fluorescence-quantified
profiles and characterized standards."

## Conditions to meet before Dec 1

1. Ground truth count. Harvest PRIDE (script ready), browse GlycoPOST and MassIVE, and count
   in-scope datasets with an independent reference (fluorescence, characterized standards such
   as GPST000578, or spike-ins). Go if there are at least 3 independent references across at
   least 2 labels; otherwise reframe validation around standards and simulation.
2. Census size. Count in-scope downloadable LC-MS datasets by year, lab, instrument and label.
   The "decade" claim stands only if the years in the catalog span it.
3. Decoy design. Decide how MS1 decoys will be generated so that they share the property
   distributions of targets (mass defect, isotope pattern, retention behaviour). The FragPipe
   MBG design (+11 Da, shared RT and IM) is the nearest precedent; test whether +11 Da decoys
   are trivially rejected by isotope-pattern scoring before adopting it. Burger, Ge and Li
   (Nat. Biotechnol. 2026) name decoy exchangeability as the assumption target-decoy methods
   must justify; GlyVerity will report that check with every result. If decoys cannot be made
   exchangeable, the fallback is an empirical-null estimate from standards or entrapment
   compositions.

## Update 2026-11-14 (evening): PRIDE harvest screened

Source: `data/catalog/harvest/` (PRIDE search, 8 keywords, 474 unique projects), screened by
`scripts/screen_pride.py` into `data/catalog/pride_screened.csv`, then checked by hand against
each record's protocols and file list. Counts below are from that check.

* 17 PRIDE projects are in scope (released-glycan LC-MS with raw files listed), spanning
  2016 to 2026 with 2019 missing. The decade span is met from PRIDE alone, before GlycoPOST and
  MassIVE are added.
* Labels in those 17 (plus two with label not yet confirmed): permethylated 4, reduced 4,
  native 3, 2-AB 3, reduced and permethylated 2, ProA and 2-AB 1, RapiFluor-MS 1,
  isobaric tag 1.
* Condition 1 (ground truth), progress: two PRIDE projects run fluorescence and MS on the same
  LC, PXD077477 (ProA and 2-AB, Orbitrap Fusion, Ex/Em 310/370 nm) and PXD078897 (RapiFluor-MS,
  HILIC-FLD-MS, Q Exactive HF-X). Together with the Zenodo 2-AB set and the GPST000578
  standards, that covers 3 labels. Not yet met: whether the fluorescence channel is stored in
  the deposited raw files has to be checked by opening one file from each.

### New finding that changes scope

Labelled HILIC, the biopharma QC workflow the brief targets, is a small share of public
repository data (3 of 17 in-scope PRIDE projects: PXD003498 native HILIC, PXD077477,
PXD078897). Most public released-glycan LC-MS data are research workflows: PGC with reduced
glycans, or C18 with permethylated glycans. Two options:

1. Keep labelled HILIC as the validation core (where fluorescence ground truth exists) and
   make the census label-agnostic, so permethylated, reduced and native data count too.
   The chemistry module already separates label from composition, so this costs little.
2. Restrict the census to labelled HILIC, accepting a much smaller census.

Decision (2026-11-14): option 1. Labelled HILIC is the validation core; the census includes all labels.

## Update 2026-11-15: first real-data evidence

In one public fetuin 2-AB run (Zenodo 4705546), two artifact types appear that fluorescence
cannot see and composition search misreports: a non-fluorescent reducing-end series
(+43.0786 Da, 30.4% of tag plus 2-AB MS1 signal) and six false "free fucosylated" glycans that
are sodium-adduct isotope peaks. Details: `docs/findings/2026-11-15_zenodo4705546_fetuin.md`.
This supports the gap statement on real data. It is one run; the census must show how common
these are.

## Things to do outside the code

* Decide whether to shorten the GPST000788 embargo or arrange reviewer access.

## Update 2026-11-20: condition 3 (decoy design), first result

* Composition decoys: target formula masses plus or minus 3, 5, 7 or 9 H (octet-rule
  violation; JUMPm, Wang et al., J. Proteome Res. 2018, doi:10.1021/acs.jproteome.8b00019).
  They keep the CHNO mass defect, and their isotope patterns are those of the target
  formulas, so isotope-pattern scoring cannot reject them trivially (the concern raised for
  +11 Da decoys above). Separate-search FDR, decoy counts scaled for decoys removed near
  targets.
* Relation (cleaning) decoys: per-family offset shifts, one family at a time; tolerances set at
  <= 5% chance per family; final chance share 3.7% on the fetuin run.
* Fetuin run after recalibration on 21 multi-charge anchors (+1.68 ppm offset; anchor error
  1.68 -> 0.32 ppm): 56 of 424 species at q <= 0.05 carry 81.3% of feature intensity;
  labelled-glycan species 50.0% at q <= 0.05 vs 0.6% above.
* Exchangeability check (15-30 ppm band): 17 target vs 12.0 decoy (ratio 1.42). Not settled
  on one run; band species include a recurring unknown near 2883 to 2884 Da. Test across
  datasets; if the ratio stays above 1, add entrapment compositions (the stated fallback).
* Status: design decided and implemented; exchangeability not yet shown.

## Update 2026-11-25: status of the three conditions before Dec 1

### Condition 1, ground truth: met as written, narrow

Fluorescence traces are stored in the deposited files and are read by GlyVerity (Agilent .d
directly; Thermo .raw through tools/thermo_channels). Four runs with FLD and MS on the same LC:

| Run | Lab | Instrument | Label | FLD peaks | TV(protonated) - TV(all assigned), 95% CI | Shuffle p |
|---|---|---|---|---|---|---|
| Fetuin, Zenodo 4705546 | Charles River | Agilent Q-TOF | 2-AB | 13 | +0.037 (+0.002, +0.085) | 0.0002 |
| IFN-beta, PXD077477 | BI-NEX | Orbitrap Fusion | 2-AB | 8 | +0.078 (-0.108, +0.190) | 0.19 |
| IFN-beta, PXD077477 (a) | BI-NEX | Orbitrap Fusion | ProA | 38 | +0.066 (+0.027, +0.111) | 0.0028 |
| IFN-beta, PXD077477 (b) | BI-NEX | Orbitrap Fusion | ProA | 35 | +0.056 (+0.025, +0.101) | 0.018 |

Three independent references (fetuin 2-AB; IFN-beta 2-AB; IFN-beta ProA) across two labels:
the stated bar. Only two laboratories, though. PXD078897 (RapiFluor-MS, Q Exactive HF-X, a
third lab and label) is next. Figure: docs/figures/fig_fld_validation.pdf.

Result: summing the ions GlyVerity assigns to each species moves MS shares toward FLD shares
in 4 of 4 runs; the interval excludes zero in 3 of 4, and moving the same ions to random
peaks makes agreement worse. Limits: after cleaning, MS still differs from FLD by TV about
0.30 in the ProA runs, and the MS bias with sialic acid count changes sign between runs, so
cleaning reduces MS bias but does not remove it.

### Condition 2, census size: catalog met, census not yet run

17 in-scope PRIDE projects, 2016 to 2026 (2019 missing); GlycoPOST and MassIVE not yet
searched. One file was out of scope on inspection (Zenodo 4705546 Orbitrap file:
glycopeptide-like MS2, nano-LC with UV 214, no FLD). Thermo .raw files are now handled on the
cluster (ThermoRawFileParser 1.4.5, mzML input, batch script), which most of the catalog needs.

### Condition 3, decoy design: design done, exchangeability not yet shown

* Relation (cleaning) decoys: offsets shifted one family at a time, tolerance per family set
  at <= 5% chance on a score combining ppm error and retention difference. Achieved chance
  share: 3.7%, 1.9%, 1.1%, 5.1% (four FLD runs). A run dominated by non-glycan features
  (glycopeptide file) gave 43%, i.e. the method declined to certify relations there.
* Composition decoys: odd-hydrogen (JUMPm design), counts scaled for removed decoys, mass
  recalibration on >= 5 multi-charge anchors. q <= 0.05 species carry 81.3%, 60.8%, 82.6%,
  76.6% of feature intensity.
* Exchangeability (15-30 ppm band, ratio 1 expected): 1.42, 0.31, 3.13, 2.95. In the ProA runs
  the excess comes from one intense family (2955.15, 3101.22, 3392.32, 3683.41 Da; NeuAc steps;
  17-19 ppm from the nearest reading), real chemistry outside the search space, not chance.
  The check must exclude explained-but-unlisted families or the search space must cover them.
  Open; the stated fallback (entrapment compositions) remains available.

### Finding that strengthens the case

An unlabelled 1-amino-1-deoxy-glycitol series (+NH3 - O, +1.0316 Da on the free glycan) appears
in both labs' data and under both reductive-amination labels. Evidence: mass (< 0.5 ppm),
consistent retention offset (+4.6 min fetuin; +8 to +9.4 min IFN-beta), FLD at 9% of
expectation where tails could be corrected (IFN-beta 2-AB), and MS2 Y1 ions 223.13 and
369.19 absent from the in-run 2-AB control. In the IFN-beta 2-AB run these forms carry more MS
signal than the labelled glycans (26.6% vs 7.0% of feature intensity) and are absent from the
published profile. The product class and its NaBH3CN chemistry are known (Figl and Altmann
2018; Wang et al. 2018); its presence as an unrecognized artifact of routine PNGase F +
reductive-amination profiles is not reported in the papers checked so far. Details:
docs/findings/2026-11-23_amino_alditol_two_labs.md.

Testable prediction: RapiFluor-MS labels the glycosylamine directly with no reductant, so the
+1.0316 Da series should be absent or far weaker in PXD078897. A positive result there would
argue against the reduction mechanism.

### Recommendation: GO for Phase 2

Conditions 1 and 3 have working implementations with real-data results; the remaining gaps
(a third lab, exchangeability, census breadth) are Phase 2 and Phase 3 work, not reasons to
stop. Phase 2 priorities in order: PXD078897 (RFMS, third lab); exchangeability check that
handles unexplained real families; then the census pipeline over the catalog.

## Update 2026-12-03: third lab, third label, and a narrower claim

### Condition 1, ground truth: three labs, three labels

PXD078897 (RFMS) has no FLD channel in the checked file, so it serves the side-product test
only. A third lab with FLD came from GlycoPOST: GPST000705 (CNR Catania; serum IgG; RapiFluor-MS
kit; Vanquish FLD in series with an Orbitrap Exploris 120; doi:10.3390/biom16060760). The void
at 2.4-2.8 min held most of the MS signal, so the window is 8-40 min; the FLD-to-MS lag
(+0.243 and +0.253 min) was matched by hand on five IgG peaks and reproduced by `--lag auto`.

All six runs now come from one code version with recorded command lines
(`scripts/slurm/fld_set.sh`); the four earlier runs reproduce their Nov 23 values exactly.

| Run | Lab | Label | FLD peaks | Absorbed intensity | TV(prot) - TV(all), 95% CI | Shuffle p |
|---|---|---|---|---|---|---|
| Fetuin, Zenodo 4705546 | 1 | 2-AB | 13 | 51.2% | +0.037 (+0.002, +0.085) | <0.001 |
| IFN-beta, PXD077477 | 2 | 2-AB | 8 | 35.0% | +0.078 (-0.108, +0.190) | 0.184 |
| IFN-beta, PXD077477 (a) | 2 | ProA | 38 | 29.5% | +0.066 (+0.027, +0.111) | 0.003 |
| IFN-beta, PXD077477 (b) | 2 | ProA | 35 | 33.3% | +0.056 (+0.025, +0.101) | 0.018 |
| IgG control, GPST000705 | 3 | RFMS | 20 | 0.7% | -0.001 (-0.002, +0.000) | 0.867 |
| IgG Ring14, GPST000705 | 3 | RFMS | 21 | 5.1% | -0.007 (-0.027, +0.016) | 0.462 |

Shuffle p recomputed from the tables (docs/figures/fig_fld_validation.pdf, six panels).

### What this changes

The Nov 25 statement "cleaning moves MS shares toward FLD shares" does not hold in general. In
the RFMS IgG runs MS already agrees with FLD (TV 0.12-0.13) and cleaning neither helps nor
hurts. The claim the data support:

> Where a run carries a substantial share of decoy-verified adduct and in-source-fragment
> signal, assigning those ions to their species moves MS profiles toward fluorescence, and
> the improvement depends on the assignment, not on the added signal (shuffle control). Where
> little signal sits in such relations, cleaning leaves the profile unchanged.

A test of the decoy calibration came out of this. Ions at +45.061 Da beside each IgG glycan
(C2H7N, e.g. dimethyl- or ethylammonium) were added as an optional carrier. In GPST000705 it
adds far more target than decoy matches (+100 vs +15.0; +64 vs +7.3), but absorbing those ions
moved MS away from FLD (TV 0.130 -> 0.183; 0.126 -> 0.158). In the other four runs it adds about
as many decoy as target matches (fetuin +20 vs +24.5), and in fetuin it lowered the cleaning
gain (+0.037 -> +0.025). Two lessons: more absorbed signal is not better on its own, and a
relation added without evidence is caught by the decoys. The carrier stays off by default.

### Side-product prediction: held

The 1-amino-1-deoxy-glycitol series is absent in three RFMS runs from two labs (PXD078897;
GPST000705 control and Ring14; n = 0 pairs each) and present under 2-AB and procainamide in two
other labs. This fits reduction by NaBH3CN during labelling. Lab and label still change
together; a lab running both chemistries on one release would separate them.

### Still open

* Exchangeability (15-30 ppm band): 1.93 (PXD078897), 1.53 and 2.04 (GPST000705), in addition
  to the ProA family noted on Nov 25. The check needs to handle real but unlisted families.
* Census breadth: the catalog pipeline has not been run beyond these runs.
* Residual MS bias per sialic acid (slope of log10 MS/FLD about -0.27 in IgG RFMS, -0.21 to
  -0.34 in ProA) is untouched by cleaning; it is an ionization effect to report, not fix.

### Recommendation: GO, with the narrower claim

The validation now spans three labs, three labels and three instruments (one Q-TOF, two Orbitraps). The headline
moves from "cleaning fixes MS profiles" to "GlyVerity shows when and how much MS profiles are
distorted by related ions, and certifies the relations with decoys". Phase 2 priorities:
exchangeability check for unlisted families; then the census over the catalog.

## Update 2026-12-04: decoy checks, adduct split, recalibration (code 6eb2416)

Two method changes, both driven by observed failures:

* Adduct relations are now two decoy-calibrated families: one cation for one proton
  ("adduct"; chance share 0.0-1.0% in all seven runs) and mixtures or isotope errors
  ("adduct_multi"; up to 26%). With one pooled family, K adducts in the IgG RFMS runs stayed
  unabsorbed, and two of them served as false recalibration anchors.
* Recalibration adds a slope only if the anchors span >= 1 kDa and the slope predicts
  left-out anchors better than an offset alone. A slope from six IgG anchors (+2.61 ppm/kDa)
  failed this test (mean leave-one-out residual 1.28 vs 0.71 ppm). The slope is kept only in
  PXD078897 (32 anchors over 2.77 kDa).

### Condition 1, FLD validation with the current code

| Run | FLD peaks | Absorbed intensity | TV(prot) - TV(all), 95% CI | Shuffle p |
|---|---|---|---|---|
| Fetuin 2-AB | 13 | 51.2% | +0.037 (+0.002, +0.085) | <0.001 |
| IFN-beta 2-AB | 9 | 35.0% | +0.082 (-0.096, +0.204) | 0.126 |
| IFN-beta ProA (a) | 38 | 29.5% | +0.066 (+0.027, +0.111) | 0.003 |
| IFN-beta ProA (b) | 35 | 33.3% | +0.056 (+0.025, +0.101) | 0.018 |
| IgG RFMS control | 12 | 3.6% | -0.005 (-0.020, +0.003) | 0.161 |
| IgG RFMS Ring14 | 21 | 5.7% | +0.001 (-0.017, +0.017) | 0.156 |

Shuffle p from the tables (figure script; shares from raw areas). The conclusion of Dec 3
stands: cleaning moves MS toward FLD where much signal sits in decoy-verified relations, and
does nothing in RFMS IgG. Caveat: in the IgG control, G0F (the main glycan, -1.05 ppm, q 0.066)
is not confident, so it is not among the 12 FLD peaks.

### Condition 3, composition FDR: exchangeability

The 15-30 ppm band is not free of real species (species per 5-ppm bin, seven runs: 54, 37, 39
in 15-30 ppm against 19, 13, 13, 23 in 30-50 ppm), so the check moved to 30-50 ppm.

| Run | 30-50 ppm target / decoy / ratio |
|---|---|
| Fetuin 2-AB | 8 / 9.1 / 0.88 |
| IFN-beta 2-AB | 0 / 1.0 / 0.00 |
| ProA (a) | 4 / 3.6 / 1.12 |
| ProA (b) | 4 / 3.9 / 1.04 |
| IgG RFMS control | 25 / 12.3 / 2.04 |
| IgG RFMS Ring14 | 16 / 8.1 / 1.98 |
| PXD078897 RFMS | 12 / 6.3 / 1.89 |

* 2-AB and ProA: decoys sample chance matches at the right rate (pooled 16 / 17.6 = 0.91).
  Composition q-values stand for these runs.
* RFMS (two labs): excess persists. Near-miss species in IgG co-elute with the main glycans and
  sit at recurring mass offsets (+83.953, +52.912, +143.033, +135.92 Da; not identified). Until
  these ions are explained, RFMS composition q-values carry "exchangeability not shown".
* Tested and rejected as the cause: odd-H decoy mass-defect offset (defect-preserving decoys
  leave the excess: pooled 1.61 vs 1.66, six runs).

### Recommendation unchanged: GO with the narrower claim

Open before v0.1: identify the RFMS near-miss offsets; report q-values with the
exchangeability status per run.

## Update, Dec 4: offsets in report mode (default)

Offset discovery (time-shift decoys, glycan-matched parents) learns ion forms per run. In report
mode, learned ions are grouped with their species but left out of quantity. Seven runs, default
settings (DEVLOG 2026-12-04 (17); figure docs/figures/fig_fld_validation):

| Run | learned offsets | confident (q <= 0.05) | FLD peaks | TV(prot) - TV(all), 95% CI | shuffle p | 30-50 ppm ratio |
|---|---|---|---|---|---|---|
| Fetuin 2-AB | none | 56 | 13 | +0.037 (+0.002, +0.085) | 0.0002 | 0.88 |
| IFN-beta 2-AB | none | 35 | 9 | +0.082 (-0.096, +0.204) | 0.126 | 0.00 |
| ProA (a) | 1 | 69 | 38 | +0.066 (+0.027, +0.111) | 0.003 | 1.26 |
| ProA (b) | 1 | 91 | 35 | +0.056 (+0.025, +0.101) | 0.018 | 1.12 |
| IgG RFMS control | 8 | 33 | 23 | -0.001 (-0.014, +0.023) | 0.126 | 1.62 |
| IgG RFMS Ring14 | 6 | 33 | 21 | +0.001 (-0.017, +0.017) | 0.156 | 2.34 |
| PXD078897 RFMS | none | 90 | n/a | n/a | n/a | 1.89 |

* Condition 2 holds as before: cleaning moves MS shares toward FLD in fetuin and both ProA runs,
  and does nothing in RFMS IgG, where it no longer costs confident species (control 16 -> 33).
* Condition 3 is unchanged: RFMS composition q-values still carry "exchangeability not shown".

Recommendation unchanged: GO with the narrower claim.

## Update, Dec 4 (late): two rounds of offset discovery (default from commit 8e4af15)

Round 2 runs discovery on the decoy-calibrated grouping; composition changes of up to three
residues and ions of ions are excluded (DEVLOG 2026-12-04 (22)-(28)). FLD tables are unchanged in
all six runs, so the FLD figure stands. Changes are confined to the GPST000705 IgG runs:

| Run | confident (1 round -> 2) | 30-50 ppm ratio | without systematic families |
|---|---|---|---|
| IgG RFMS control | 33 -> 31 | 1.62 -> 1.13 | 1.58 -> 0.97 |
| IgG RFMS Ring14 | 33 -> 32 | 2.34 -> 1.92 | 1.54 -> 1.25 |
| PXD078897 RFMS | 90 -> 90 | 1.89 -> 1.89 | 1.63 -> 1.63 |

* Condition 3 (exchangeability): in GPST000705 the 30-50 ppm excess was mostly unlearned glycan
  ion forms; with them grouped, the control passes after the family filter and Ring14 is close.
  PXD078897 is unchanged and still open.
