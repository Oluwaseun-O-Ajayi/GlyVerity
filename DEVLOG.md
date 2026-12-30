# GlyVerity development log

## 2026-11-14

**Goal:** Start Phase 1: repo scaffold, prior-art check, claim verification, seed dataset catalog.

**Done**
* Package skeleton (`src/glyverity`), MIT, Python 3.10+, CI on 3.10 to 3.13 (ruff, pytest).
* `chemistry.py`: residue, label and charge-carrier masses from elemental formulas.
  17 tests pass, including Man5 = 1234.4334 Da, 2-AB = +120.0687 Da, ProA = +219.1735 Da.
* `evidence.py`: plugin interface and registry for evidence layers.
* `docs/phase1/prior_art.md`: 11 released-glycan tools, 4 adjacent precedents, 4 libraries.
* `docs/phase1/claims_verification.md`: 9 claims checked.
* `docs/phase1/go_no_go.md`: interim conditional go, refined gap statement.
* `data/catalog/datasets.csv`: 9 seed rows; `scripts/harvest_pride.py` for the cluster.

**Findings**
* MS1 composition decoys already exist (GlycReSoft 2012). The novelty is artifact
  pre-annotation (incl. label side-products) plus calibrated q-values, not FDR itself.
* GlycoGenius (Nat. Commun. 2025) is the closest active tool: MS1, adducts, isotopes,
  ProA and 2-AB, but threshold filters only, no decoys described, no ISF or label side-products.
* The khipu preprint was misstated in the brief: in metabolomics ISFs are under 10% of features.
* The FDA September 2025 guidance is "Development of Therapeutic Protein Biosimilars:
  Comparative Analytical Assessment and Other Quality-Related Considerations" (FDA-2019-D-2102).
* The +260.200 Da series in GPST000788 equals ProA plus acetonitrile (41.0265 Da).
* Repositories (Zenodo, GlycoPOST, PRIDE, MassIVE) are not reachable from the build workspace;
  harvesting runs on the cluster.

**Evening update**
* PRIDE harvest run on the cluster and pushed (474 unique projects).
* `scripts/screen_pride.py` added: keyword triage, then manual check of protocols and files.
* 17 in-scope PRIDE projects added to the catalog (2016 to 2026). Two run fluorescence and MS
  in the same LC run: PXD077477 (ProA and 2-AB) and PXD078897 (RapiFluor-MS).
* Most public data are PGC/reduced or C18/permethylated, not labelled HILIC. Decision: labelled
  HILIC is the validation core; the census includes all labels.

* Lag re-run: +0.037 min, Pearson r 0.903 (window 15 to 50 min).
* Hand check of windowed spectra (2+ and 3+ ions agree within 2 ppm in every case):
  * 31.7 min (FLD and MS): Hex6HexNAc5NeuAc2 2-AB, +2.9 ppm. 36.8 min: Hex6HexNAc5NeuAc3 2-AB, +1.6 ppm.
  * 30.7 min (MS only): neutral 2630.9995 Da. 35.8 min (MS only): neutral 2922.0940 Da.
    They differ by one NeuAc (291.0945 Da). Each is 76.99 Da lighter than the 2-AB form of the
    glycan eluting about 1 min later. No composition (Hex, HexNAc, dHex, NeuAc, NeuGc; free,
    2-AB, reduced; acetyl, sulfate, phosphate, water loss) fits within 5 ppm.
  * Hypothesis: free glycan + 43.0786 Da (reductive amination with a C3H9N amine) after a
    +2 ppm calibration offset. Test: Y1 ion at m/z 265.1758 in MS2.
* First-pass matcher lessons for Phase 2: rank by more than ppm; constrain charge by isotope
  spacing; do not assume the monoisotopic peak is the most intense; the M+1 of a 2+ ion
  (1355.5039) matched Man5-2AB 1+ at -4 ppm.
* Added `scripts/ms2_diagnostic.py`.
* MS2 result: the four MS-only precursors (1316.51, 878.01, 1462.05, 975.04) show glycan oxonium
  ions (204.087, 366.140, 292.103, 274.092) and Y1 at 265.17 (GlcNAc + 43.08), and no 2-AB Y1
  (342.166). The 2-AB controls 1355.00, 903.67 and 1000.70 show 342.165 and no 265.17
  (1500.55 had 7 scans and showed neither). Conclusion: triantennary di- and trisialylated
  glycans carrying a non-fluorescent reducing-end group of net +C3H9N-O (+43.0786 Da).
  Predicted m/z for that group: 1316.5042, 878.0052, 1462.0519, 975.0370 (observed +0.9 to
  +3.2 ppm, in line with the +2 ppm offset seen on the 2-AB glycans).
* Possible origin (hypothesis): acetone was used to remove unreacted 2-AB after labelling with
  cyanoborohydride (Zenodo record description); reductive amination with acetone can add an
  isopropyl group. Not testable without new experiments; report masses and fragments only.
* Added `glyverity.xic` and `scripts/label_series.py` (MS1 area per reducing-end group).
* label_series result: tag/2-AB area 0.350 to 0.461 over 8 compositions (pooled 0.436, 30.4%
  of tag plus 2-AB signal); tag elutes 0.48 to 1.15 min earlier. All six "free + dHex" hits are
  the M+4 isotope of the Na adduct of the co-eluting 2-AB glycan (1.9 to 3.0 ppm). The script's
  own summary line mixes in that interference and is not to be quoted.
* Full record: `docs/findings/2026-11-15_zenodo4705546_fetuin.md`.

* Added `glyverity.candidates` (targeted candidates, single-pass XIC extraction) and
  `glyverity.layers` with two registered evidence layers: `AdductIsotopeIsobar` (k Na/K/NH4
  exchanges plus n 13C, co-elution, stronger partner) and `LabelSideProductSeries` (ratio CV,
  same-sign RT shift, fluorescence fraction). Tests reproduce the fetuin relations.
  `scripts/run_layers.py` applies both over 350 compositions x 3 end groups.

* First `run_layers.py` run (fetuin): main 2-AB glycans unflagged; Hex8HexNAc6NeuAc1 2-AB
  correctly flagged as the Na adduct of the C3H9N-RA form of Hex6HexNAc5NeuAc3 (+0.8 ppm).
  Two flaws: (1) compositions with identical elemental formulas (dHex + NeuGc = Hex + NeuAc)
  were separate rows with identical signal; (2) the series test paired noise rows minutes
  apart (CV 1.3 to 1.5, mixed shift signs). Fixed: candidates merged by formula
  (350 compositions -> 290 formulas, 60 with isomeric alternatives listed); series test now
  pairs within 2 min, reference >= 1% of top, robust spread (MAD of log10 ratio) and
  same-sign fraction >= 0.8.
* Lead: two improbable 2-AB hits (Hex3HexNAc6NeuAc2/3NeuGc1) co-elute with the two main
  glycans at +24.011 Da; no adduct-isotope relation within 5 ppm.

* Re-run: C3H9N-RA vs 2-AB is a SERIES (n=24, ratio median 0.381, MAD log10 0.069, shift
  median -0.93 min, same sign 1.00, fluorescence fraction 0.43); free vs 2-AB n=0. Main 2-AB
  glycans unflagged. Hex8HexNAc6 2-AB flagged as Na adduct of the C3H9N-RA form of
  Hex6HexNAc5NeuAc2 (+0.9 ppm).
* Isotope shadow found: Hex6HexNAc6dHex1NeuAc1 and Hex5HexNAc6NeuAc1NeuGc1 (27.817 min, same
  area) differ by dHex + Hex - NeuGc = 1.0204 Da, 6 ppm from one 13C step (1.0034 Da), inside
  the 10 ppm XIC window. Isobar tolerance now defaults to the XIC tolerance.
  Hypothesis to test on GPST000788: part of the +1.020 Da series may be this composition
  coincidence rather than a label side-product.
* Summary now split by artifact type; added `recurring_deltas` (report-only).

* Re-run (10 ppm isobar): adduct/isotope 22.0%, side-product series 12.1%, unflagged 65.8%
  of candidate MS1 area. Series stable (n=20, ratio 0.381, MAD 0.077, shift -0.90 min).
  Recurring deltas: -1.0204 x4 (lighter weaker candidate's M+1 channel on the stronger one's
  monoisotopic peak; fixed by allowing n = -1 in isobar offsets); +15.9949 and +31.9898
  (NeuGc vs NeuAc, Hex vs dHex), -41.9841 (2-AB vs Hex), +25.0316 (-2 Hex + HexNAc + dHex):
  composition arithmetic between hypotheses, mostly improbable compositions.
* Conclusion: "unflagged" is not "real". A wide composition space yields coincidental
  matches; the decoy FDR step and a biosynthetic plausibility prior are needed next.

* Confirmed: -1.0204 pairs flagged; 7 main 2-AB glycans unflagged. Error found: the search
  filter (sialic acids <= HexNAc - 2) excluded Hex6HexNAc5NeuAc4, a real fluorescent glycan
  (39.68 min). Filter relaxed to <= HexNAc - 1 (476 compositions, 392 formulas).
* Delta mining surfaced -453.1482 Da x2 (Hex + NeuAc) between co-eluting 2-AB candidates and
  the two main glycans: in-source loss of a sialylated galactose. Added `InSourceFragment`
  layer (same end group, co-elution, weaker and lighter by a listed neutral loss).
* Summary now reports four classes: adduct/isotope, in-source fragment, side-product series,
  unflagged.

* Re-run (476 compositions): all 8 main 2-AB glycans present and unflagged, including
  Hex6HexNAc5NeuAc4. In-source fragments flagged: Hex5HexNAc5NeuAc1/2/3 2-AB as -Hex+NeuAc of
  A3S2/A3S3/A3S4, co-eluting. Series unchanged (n=20, ratio 0.381, MAD 0.060, -0.91 min).
* Ambiguous: Hex5HexNAc4NeuAc3 2-AB (36.33 min, FLD 1.89) flagged as Na adduct of
  Hex9HexNAc5 2-AB (hypotheses 5.2 ppm apart). "Stronger explains weaker" cannot decide; needs
  MS2 of m/z 1317.98 or a plausibility prior. Recorded as ambiguous, not artifact.
* Methods notes: (1) relation errors are between theoretical masses, so residue-loss relations
  are exact; evidence is co-elution plus the 10 ppm XIC window. (2) Area shares summed over
  candidates depend on the search space (adduct/isotope 22% -> 32% when the space grew), because
  one ion can fall in several candidates' windows. Not a census metric.

* Feature-first pipeline built: `glyverity.features` (MS1 scans -> OpenMS MSExperiment;
  MassTraceDetection, ElutionPeakDetection, FeatureFindingMetabo; mzML export; works with old
  and new pyOpenMS call styles), `glyverity.census` (species grouping over charge states and
  Na/K/NH4 adduct ions, composition assignment, one class per feature), and
  `scripts/census_run.py`. pyOpenMS 3.6.0 finding: with the noise threshold above all
  background, MassTraceDetection returns no traces (min_sample_rate); keep noise below
  background. Synthetic end-to-end test classifies every planted feature correctly.

* First census run (fetuin, pyOpenMS 3.6.0 on cluster): 668 MS1 scans -> 1139 features ->
  987 species. Top features correct (A3S3, A3S2, A2S2 2-AB, labelled glycan). Shares:
  labelled 23.1%, other end group 10.7%, ISF 0.7%, adduct/isotope 2.0%, adduct ion 11.6%,
  ambiguous 0.4%, unassigned 51.5%. Three faults: (1) A3S3 2+ and 3+ apexes 0.14 min apart
  split into two species (rt_tol 0.1 too tight; now 0.2); (2) [M+H+Na]2+ of A3S2 (1365.99,
  6th strongest) unassigned because its 3+ partner formed a species first and pass 2 only
  re-homed single features (now whole species are compared); (3) series test lacked FLD
  (now read, with --lag). Added an unassigned-feature report with deltas to co-eluting species.
  These shares are superseded by the next run.

* Census run 2: 1139 features -> 892 species. C3H9N-RA SERIES (n=8, ratio 0.403, spread 0.059,
  shift -0.89 min, fluorescence fraction 0.34). Shares: labelled 21.8%, other end group 2.9%,
  side-product 7.7%, ISF 0.9%, adduct/isotope 0.3%, adduct ion 25.9%, ambiguous 0.4%,
  unassigned 40.0%. Unassigned patterns (checked by arithmetic):
  * mixed Na/K salts beyond the charge: 1530.5130 2+ = A3S3 + Na + K - 2H; 1395.9567 2+ =
    A3S2 + 2Na + K - 3H (2.5 ppm);
  * envelopes split into 1+ features (pairs 0.5017 apart) and monoisotopic picked +4 (1502.5533);
  * oxonium ion 657.235 (NeuAc-Hex-HexNAc, 657.2349) co-eluting with main glycans;
  * 2880.047 Da at 41.6 min (2+ 1441.0292, 3+ 961.0240), no FLD = free A3S3 + NH3 - O
    (amino-alditol, 2880.0423, 1.6 ppm). Hypothesis; MS2 test: Y1 at 223.1288.
* Added: mixed-cation exchange combos (up to 4, any mix of Na/K/NH4) in species grouping and
  isobar layer; isotope-error relations (+1 to +4) in species grouping; `repair_charges`
  (merge split envelopes); oxonium-ion reclassification; NH3-RA end group; amino-alditol Y1 in
  `ms2_diagnostic.py`.

* Census run 3: 6 split envelopes merged; 630 species. C3H9N-RA SERIES (n=8, ratio 0.421,
  spread 0.033). Shares: labelled 21.7%, other end group 7.2%, side-product 7.7%, ISF 2.7%,
  adduct/isotope 0.1%, adduct ion 38.8%, ambiguous 0.2%, unassigned 21.6%.
* MS2 of the 2880 Da species: 961.02 (3+) shows Y1 223.1278 (amino-alditol, -4.9 ppm, 4.9%)
  and neither 342.166 nor 265.176; 1441.03 (2+) shows no Y1 of any kind. Controls clean
  (1000.70: 342 only; 975.04: 265 only). Amino-alditol supported, not proven.
* Fixes: split-envelope repair window 0.05 -> 0.3 min (real pairs 0.1 to 0.26 min apart);
  series max shift 2 -> 6 min (NH3-RA elutes about 4.8 min after 2-AB); in-source losses
  with 0 to 2 isotope errors added to species grouping and classified as in-source
  fragments (e.g. 1355.5004 2+ = A3S3 - NeuAc, M+1 picked).

**Next (Phase 2 design correction)**
* Feature-first census: detect each MS1 feature once (isotope envelope, charge, apex), then
  classify it (labelled glycan, side product, adduct/isotope, in-source fragment, unexplained).
  Shares of observed feature intensity are the census metric.
* Common input format: write Agilent runs (via rainbow) to mzML with pyOpenMS; Thermo runs via
  MSConvert; feature finding with OpenMS FeatureFinderMetabo or an envelope finder on centroids.
* Then decoys and q-values at the feature-assignment level.
* Download one glycan raw file each from PXD077477 and PXD078897; check for a fluorescence channel.
* Browse GlycoPOST and MassIVE; add rows to the catalog.
* Count fluorescence-paired and standards-based ground truth sets (go/no-go condition 1).
* Finish prior-art items marked "pending" and "not yet checked".

## 2026-11-15

**Goal:** Close the Phase 1 verification items and stage the first ground-truth data.

**Done**
* FDA September 2025 guidance wording checked against the PDF (pp. 11, 12, 14); claim reworded.
* Scope decision recorded: labelled HILIC is the validation core; the census includes all labels.
* Zenodo 4705546 (Smith 2021, CC BY 4.0): three runs downloaded to the cluster at
  `~/glyverity_data/raw/zenodo_4705546`; MD5 sums match `data/catalog/checksums/`.
* Both Agilent runs (fetuin, IgG) contain `FLD1.cg` (fluorescence) and `MSPeak.bin` (MS).

* Added `glyverity.io_agilent` (reads FLD traces and MSPeak.bin centroids via rainbow-api 1.5.5,
  LGPL-3.0, optional extra `agilent`) and `scripts/inspect_agilent_d.py` (inventory, CSV export,
  FLD vs TIC figure). Tested on stand-in data only; not yet run on the real files.

* Decision: no patent. GlyVerity stays open (MIT) for unrestricted adoption. Added CITATION.cff.

* First real run (fetuin Agilent): FLD and MS both read. FLD dominated by an early saturated
  peak (about 1 to 2 min, likely excess 2-AB); glycans elute about 18 to 46 min. MS TIC
  alternates scan to scan, consistent with interleaved MS1 and MS/MS scans.
* Reader now reads per-scan records, keeps MS1 scans when an MSLevel field exists, and reports
  the fields found. Script takes `--window START END`. rainbow-api pinned to 1.5.5.

* Fetuin Agilent run, window 15 to 50 min: 2050 MS1 of 9346 scans (7296 MS2). FLD and MS1 TIC
  share apexes near 19.4, 23.6, 26.8, 29.2, 31.7, 34.2, 36.8 and 39.6 min (read from the
  figure, not yet computed). MS1 TIC peaks near 30.7 and 35.8 min (about 0.9e6) and smaller ones
  near 33.3, 41.7 and 44.5 min have no FLD counterpart. Hypothesis to test: MS-only species
  (unlabelled, in-source fragments, adducts, contaminants).
* IgG Agilent run: MS not readable; the deposit lacks MSScan.bin, MSScan.xsd and MSTS.xml.
* Added `glyverity.align.estimate_lag` (cross-correlation; tested on a known 0.12 min shift)
  and lag reporting in the inspect script. pyproject licence moved to SPDX form.

* Fetuin run: MS lags FLD by +0.037 min (2.2 s). The printed correlation (1.021) was wrong:
  the estimator centred on the median, not the mean. Fixed to a Pearson correlation; re-run due.
* IgG run confirmed: no MSScan files in AcqData.
* Added `glyverity.annotate` and `scripts/peak_spectra.py`: summed MS1 spectra per window,
  isotope flags, and composition matching (free and 2-AB; H+, Na+, K+, NH4+; z 1 to 3).

* Lag re-run: +0.037 min, Pearson r 0.903 (window 15 to 50 min).
* Hand check of windowed spectra (2+ and 3+ ions agree within 2 ppm in every case):
  * 31.7 min (FLD and MS): Hex6HexNAc5NeuAc2 2-AB, +2.9 ppm. 36.8 min: Hex6HexNAc5NeuAc3 2-AB, +1.6 ppm.
  * 30.7 min (MS only): neutral 2630.9995 Da. 35.8 min (MS only): neutral 2922.0940 Da.
    They differ by one NeuAc (291.0945 Da). Each is 76.99 Da lighter than the 2-AB form of the
    glycan eluting about 1 min later. No composition (Hex, HexNAc, dHex, NeuAc, NeuGc; free,
    2-AB, reduced; acetyl, sulfate, phosphate, water loss) fits within 5 ppm.
  * Hypothesis: free glycan + 43.0786 Da (reductive amination with a C3H9N amine) after a
    +2 ppm calibration offset. Test: Y1 ion at m/z 265.1758 in MS2.
* First-pass matcher lessons for Phase 2: rank by more than ppm; constrain charge by isotope
  spacing; do not assume the monoisotopic peak is the most intense; the M+1 of a 2+ ion
  (1355.5039) matched Man5-2AB 1+ at -4 ppm.
* Added `scripts/ms2_diagnostic.py`.
* MS2 result: the four MS-only precursors (1316.51, 878.01, 1462.05, 975.04) show glycan oxonium
  ions (204.087, 366.140, 292.103, 274.092) and Y1 at 265.17 (GlcNAc + 43.08), and no 2-AB Y1
  (342.166). The 2-AB controls 1355.00, 903.67 and 1000.70 show 342.165 and no 265.17
  (1500.55 had 7 scans and showed neither). Conclusion: triantennary di- and trisialylated
  glycans carrying a non-fluorescent reducing-end group of net +C3H9N-O (+43.0786 Da).
  Predicted m/z for that group: 1316.5042, 878.0052, 1462.0519, 975.0370 (observed +0.9 to
  +3.2 ppm, in line with the +2 ppm offset seen on the 2-AB glycans).
* Possible origin (hypothesis): acetone was used to remove unreacted 2-AB after labelling with
  cyanoborohydride (Zenodo record description); reductive amination with acetone can add an
  isopropyl group. Not testable without new experiments; report masses and fragments only.
* Added `glyverity.xic` and `scripts/label_series.py` (MS1 area per reducing-end group).
* label_series result: tag/2-AB area 0.350 to 0.461 over 8 compositions (pooled 0.436, 30.4%
  of tag plus 2-AB signal); tag elutes 0.48 to 1.15 min earlier. All six "free + dHex" hits are
  the M+4 isotope of the Na adduct of the co-eluting 2-AB glycan (1.9 to 3.0 ppm). The script's
  own summary line mixes in that interference and is not to be quoted.
* Full record: `docs/findings/2026-11-15_zenodo4705546_fetuin.md`.

* Added `glyverity.candidates` (targeted candidates, single-pass XIC extraction) and
  `glyverity.layers` with two registered evidence layers: `AdductIsotopeIsobar` (k Na/K/NH4
  exchanges plus n 13C, co-elution, stronger partner) and `LabelSideProductSeries` (ratio CV,
  same-sign RT shift, fluorescence fraction). Tests reproduce the fetuin relations.
  `scripts/run_layers.py` applies both over 350 compositions x 3 end groups.

* First `run_layers.py` run (fetuin): main 2-AB glycans unflagged; Hex8HexNAc6NeuAc1 2-AB
  correctly flagged as the Na adduct of the C3H9N-RA form of Hex6HexNAc5NeuAc3 (+0.8 ppm).
  Two flaws: (1) compositions with identical elemental formulas (dHex + NeuGc = Hex + NeuAc)
  were separate rows with identical signal; (2) the series test paired noise rows minutes
  apart (CV 1.3 to 1.5, mixed shift signs). Fixed: candidates merged by formula
  (350 compositions -> 290 formulas, 60 with isomeric alternatives listed); series test now
  pairs within 2 min, reference >= 1% of top, robust spread (MAD of log10 ratio) and
  same-sign fraction >= 0.8.
* Lead: two improbable 2-AB hits (Hex3HexNAc6NeuAc2/3NeuGc1) co-elute with the two main
  glycans at +24.011 Da; no adduct-isotope relation within 5 ppm.

* Re-run: C3H9N-RA vs 2-AB is a SERIES (n=24, ratio median 0.381, MAD log10 0.069, shift
  median -0.93 min, same sign 1.00, fluorescence fraction 0.43); free vs 2-AB n=0. Main 2-AB
  glycans unflagged. Hex8HexNAc6 2-AB flagged as Na adduct of the C3H9N-RA form of
  Hex6HexNAc5NeuAc2 (+0.9 ppm).
* Isotope shadow found: Hex6HexNAc6dHex1NeuAc1 and Hex5HexNAc6NeuAc1NeuGc1 (27.817 min, same
  area) differ by dHex + Hex - NeuGc = 1.0204 Da, 6 ppm from one 13C step (1.0034 Da), inside
  the 10 ppm XIC window. Isobar tolerance now defaults to the XIC tolerance.
  Hypothesis to test on GPST000788: part of the +1.020 Da series may be this composition
  coincidence rather than a label side-product.
* Summary now split by artifact type; added `recurring_deltas` (report-only).

* Re-run (10 ppm isobar): adduct/isotope 22.0%, side-product series 12.1%, unflagged 65.8%
  of candidate MS1 area. Series stable (n=20, ratio 0.381, MAD 0.077, shift -0.90 min).
  Recurring deltas: -1.0204 x4 (lighter weaker candidate's M+1 channel on the stronger one's
  monoisotopic peak; fixed by allowing n = -1 in isobar offsets); +15.9949 and +31.9898
  (NeuGc vs NeuAc, Hex vs dHex), -41.9841 (2-AB vs Hex), +25.0316 (-2 Hex + HexNAc + dHex):
  composition arithmetic between hypotheses, mostly improbable compositions.
* Conclusion: "unflagged" is not "real". A wide composition space yields coincidental
  matches; the decoy FDR step and a biosynthetic plausibility prior are needed next.

* Confirmed: -1.0204 pairs flagged; 7 main 2-AB glycans unflagged. Error found: the search
  filter (sialic acids <= HexNAc - 2) excluded Hex6HexNAc5NeuAc4, a real fluorescent glycan
  (39.68 min). Filter relaxed to <= HexNAc - 1 (476 compositions, 392 formulas).
* Delta mining surfaced -453.1482 Da x2 (Hex + NeuAc) between co-eluting 2-AB candidates and
  the two main glycans: in-source loss of a sialylated galactose. Added `InSourceFragment`
  layer (same end group, co-elution, weaker and lighter by a listed neutral loss).
* Summary now reports four classes: adduct/isotope, in-source fragment, side-product series,
  unflagged.

* Re-run (476 compositions): all 8 main 2-AB glycans present and unflagged, including
  Hex6HexNAc5NeuAc4. In-source fragments flagged: Hex5HexNAc5NeuAc1/2/3 2-AB as -Hex+NeuAc of
  A3S2/A3S3/A3S4, co-eluting. Series unchanged (n=20, ratio 0.381, MAD 0.060, -0.91 min).
* Ambiguous: Hex5HexNAc4NeuAc3 2-AB (36.33 min, FLD 1.89) flagged as Na adduct of
  Hex9HexNAc5 2-AB (hypotheses 5.2 ppm apart). "Stronger explains weaker" cannot decide; needs
  MS2 of m/z 1317.98 or a plausibility prior. Recorded as ambiguous, not artifact.
* Methods notes: (1) relation errors are between theoretical masses, so residue-loss relations
  are exact; evidence is co-elution plus the 10 ppm XIC window. (2) Area shares summed over
  candidates depend on the search space (adduct/isotope 22% -> 32% when the space grew), because
  one ion can fall in several candidates' windows. Not a census metric.

* Feature-first pipeline built: `glyverity.features` (MS1 scans -> OpenMS MSExperiment;
  MassTraceDetection, ElutionPeakDetection, FeatureFindingMetabo; mzML export; works with old
  and new pyOpenMS call styles), `glyverity.census` (species grouping over charge states and
  Na/K/NH4 adduct ions, composition assignment, one class per feature), and
  `scripts/census_run.py`. pyOpenMS 3.6.0 finding: with the noise threshold above all
  background, MassTraceDetection returns no traces (min_sample_rate); keep noise below
  background. Synthetic end-to-end test classifies every planted feature correctly.

* First census run (fetuin, pyOpenMS 3.6.0 on cluster): 668 MS1 scans -> 1139 features ->
  987 species. Top features correct (A3S3, A3S2, A2S2 2-AB, labelled glycan). Shares:
  labelled 23.1%, other end group 10.7%, ISF 0.7%, adduct/isotope 2.0%, adduct ion 11.6%,
  ambiguous 0.4%, unassigned 51.5%. Three faults: (1) A3S3 2+ and 3+ apexes 0.14 min apart
  split into two species (rt_tol 0.1 too tight; now 0.2); (2) [M+H+Na]2+ of A3S2 (1365.99,
  6th strongest) unassigned because its 3+ partner formed a species first and pass 2 only
  re-homed single features (now whole species are compared); (3) series test lacked FLD
  (now read, with --lag). Added an unassigned-feature report with deltas to co-eluting species.
  These shares are superseded by the next run.

* Census run 2: 1139 features -> 892 species. C3H9N-RA SERIES (n=8, ratio 0.403, spread 0.059,
  shift -0.89 min, fluorescence fraction 0.34). Shares: labelled 21.8%, other end group 2.9%,
  side-product 7.7%, ISF 0.9%, adduct/isotope 0.3%, adduct ion 25.9%, ambiguous 0.4%,
  unassigned 40.0%. Unassigned patterns (checked by arithmetic):
  * mixed Na/K salts beyond the charge: 1530.5130 2+ = A3S3 + Na + K - 2H; 1395.9567 2+ =
    A3S2 + 2Na + K - 3H (2.5 ppm);
  * envelopes split into 1+ features (pairs 0.5017 apart) and monoisotopic picked +4 (1502.5533);
  * oxonium ion 657.235 (NeuAc-Hex-HexNAc, 657.2349) co-eluting with main glycans;
  * 2880.047 Da at 41.6 min (2+ 1441.0292, 3+ 961.0240), no FLD = free A3S3 + NH3 - O
    (amino-alditol, 2880.0423, 1.6 ppm). Hypothesis; MS2 test: Y1 at 223.1288.
* Added: mixed-cation exchange combos (up to 4, any mix of Na/K/NH4) in species grouping and
  isobar layer; isotope-error relations (+1 to +4) in species grouping; `repair_charges`
  (merge split envelopes); oxonium-ion reclassification; NH3-RA end group; amino-alditol Y1 in
  `ms2_diagnostic.py`.

* Census run 3: 6 split envelopes merged; 630 species. C3H9N-RA SERIES (n=8, ratio 0.421,
  spread 0.033). Shares: labelled 21.7%, other end group 7.2%, side-product 7.7%, ISF 2.7%,
  adduct/isotope 0.1%, adduct ion 38.8%, ambiguous 0.2%, unassigned 21.6%.
* MS2 of the 2880 Da species: 961.02 (3+) shows Y1 223.1278 (amino-alditol, -4.9 ppm, 4.9%)
  and neither 342.166 nor 265.176; 1441.03 (2+) shows no Y1 of any kind. Controls clean
  (1000.70: 342 only; 975.04: 265 only). Amino-alditol supported, not proven.
* Fixes: split-envelope repair window 0.05 -> 0.3 min (real pairs 0.1 to 0.26 min apart);
  series max shift 2 -> 6 min (NH3-RA elutes about 4.8 min after 2-AB); in-source losses
  with 0 to 2 isotope errors added to species grouping and classified as in-source
  fragments (e.g. 1355.5004 2+ = A3S3 - NeuAc, M+1 picked).

**Next (Phase 2 design correction)**
* Feature-first census: detect each MS1 feature once (isotope envelope, charge, apex), then
  classify it (labelled glycan, side product, adduct/isotope, in-source fragment, unexplained).
  Shares of observed feature intensity are the census metric.
* Common input format: write Agilent runs (via rainbow) to mzML with pyOpenMS; Thermo runs via
  MSConvert; feature finding with OpenMS FeatureFinderMetabo or an envelope finder on centroids.
* Then decoys and q-values at the feature-assignment level.
* Extract the m/z values under the MS-only peaks and check them against labelled and
  unlabelled glycan compositions, adducts and in-source fragments.
* Download one glycan raw file each from PXD077477 and PXD078897; check for a fluorescence channel.
* Browse GlycoPOST and MassIVE; add rows to the catalog.

## 2026-11-15 (late): series fluorescence check, lone 1+ features

**Goal:** fix the two faults found in census run 4.

* Run 4: 19 split envelopes merged; 585 species. C3H9N-RA SERIES (n=8, ratio 0.411, spread
  0.024, shift -0.89 min, FF 0.34). NH3-RA n=8, ratio 0.188, spread 0.068, shift +4.57 min,
  FF 3.11 -> rejected. Shares: labelled 21.5%, other end group 7.0%, side-product 7.7%,
  ISF 3.9%, adduct/isotope 0.1%, adduct ion 41.4%, ambiguous 0.2%, unassigned 18.3%.
* NH3-RA rejection traced to the test, not the data: forms eluting 4.6 min after their 2-AB
  partner sit on other 2-AB glycans' FLD peaks, and a small ratio makes the expected FLD tiny.
  Fix: pairs whose test apex lies within 0.3 min of any 2-AB apex are left out of the
  fluorescence fraction; with no clear pair the result is "untested" and the decision rests on
  ratio and shift consistency. This also lets the series test run on datasets with no FLD.
* Free-isotope alternative for NH3-RA (+1.0034 vs +1.0316 Da) ruled out: the free
  monoisotopic species is absent (free series n=0).
* Split-envelope repair now uses intensity-weighted RT (1194.4162, A2S2 disodium salt, had
  taken the first peak's time, 0.21 min from its parent).
* Co-elution tolerance 0.2 -> 0.25 min; oxonium window 0.3 min (657.235 is 0.205 min from A3S4).
* A lone 1+ feature that matches no relation is retried as 2+ and 3+ (1530.5130 = A3S3 Na+K
  salt as 2+). Labelled "(read as z+)" so these can be counted separately.
* Tests: 61 passed (3 new).

**Next:** re-run census on the cluster; then decoys and q-values.

## 2026-11-15 (late, 2): run 5 and a decoy check on grouping

* Run 5: 428 species (585 in run 4). NH3-RA n=8, ratio 0.180, spread 0.034, shift +4.57 min,
  fluorescence fraction 2.46 over 6 clear pairs -> still rejected. C3H9N-RA SERIES (ratio
  0.424, spread 0.033, FF 0.19 over 5 clear pairs). Shares: labelled 21.4%, other end group
  6.9%, side-product 7.7%, ISF 4.7%, adduct/isotope 0.1%, adduct ion 48.3%, ambiguous 0.1%,
  unassigned 10.7%.
* Concern: the unassigned drop (18.3 -> 10.7%) went almost entirely into "adduct ion"
  (41.4 -> 48.3%). Pass 2 tests about 200 offsets, three charge readings for lone 1+ features
  and several parents per window at 10 ppm, so chance matches are possible. Added a decoy
  estimate: every relation offset is shifted by a non-chemical amount (0.23, 0.41, 0.59,
  0.77 Da) and the absorptions counted. Not trusted until that is run.
* A formula search for the recurring +217.878 Da delta (seen on two 2-AB parents) returns many
  salt/acid combinations within 2 mDa. Not identified; a combinatorial search alone cannot
  decide it. Needs the isotope pattern (37Cl, 41K) of those features.
* NH3-RA: the fluorescence test is not being adjusted again to change its answer. Added
  `--series-detail` to print each pair's FLD values for inspection.

## 2026-11-15 (late, 3): decoy result, dimers, FLD tail correction

* Decoy grouping (offset shifts 0.23/0.41/0.59/0.77 Da): 38.0 of 665 absorbed features
  (5.7%), 3.1% of absorbed intensity, are chance matches; re-read 1+ features 10.5 of 117
  (9.0%). Absorbed intensity is 51.0% of total, of which about 1.6 points are chance. The
  grouping step holds; the re-read rule is the weakest part and stays reported separately.
* 2008.3909 (3+, 36.837 min) = [2M+Na+2H]3+ of Hex6HexNAc5NeuAc3 2-AB picked at M+2,
  0.3 ppm, co-eluting with the monomer (36.790 min). Added non-covalent dimer relations
  (2M plus the same exchanges and isotope errors, tried after all monomer relations) and a
  "dimer ion" class. Covered by the decoy shift.
* NH3-RA pair table: high fluorescence fractions sit on tails of strong 2-AB peaks
  (31.269 min is 0.46 min after A3S2 2-AB, FLD 6.36; reads 1.76 vs 0.38 expected). The two
  pairs about 2 min or more from any paired 2-AB apex (41.586, 44.492 min) read 7% and 13% of
  expected. The fixed 0.3 min clearance is narrower than the detector's tailing.
* Replaced the fixed clearance with a tail correction: median normalised FLD peak shape from
  isolated 2-AB peaks (each side separately), neighbours' predicted tails subtracted at the
  test apex; a pair is used only when the predicted tail is no larger than the FLD expected
  from the test form. Rule set from 2-AB peaks only; applies to both series. Tests cover a
  non-fluorescent form on a tail (accepted) and a fluorescent one (rejected).
* Tests: 65 passed.

## 2026-11-15 (late, 4): run 6 exposed two faults

* Run 6: 378 species; chance absorptions rose to 10.3% of absorbed features (5.7% before
  dimers), decoy mean 73.5 vs 38.0. About 35 extra chance absorptions against 115 target
  dimer features: the dimer relation as built had a chance rate near 30%. Cause: about 175
  more offsets at twice the parent mass, and dimers allowed for features without a measured
  charge ([2M+2zH]2z+ sits at the m/z of [M+zH]z+, so only isotope spacing tells them apart).
  Fix: dimers only for species whose features all have 2 or more isotopes, never for re-read
  1+ features. Decoy counts now reported per relation family.
* Tail correction failed a sanity check: predicted tails exceeded observed FLD (6.14 vs 0.51
  at 30.713 min; 15 vs 4.65 at 36.542 min). Cause: neighbours were taken from MS label
  candidates, so co-eluting candidates counted one FLD peak several times, and weak
  candidates carried a neighbour's FLD as their own height. Fix: FLD peaks detected in the
  trace itself (each counted once, 1% prominence); a pair is dropped as a model failure if
  the predicted tail exceeds the observed FLD by more than 10%.
* Run-6 verdicts not used: C3H9N-RA "untested" and NH3-RA "SERIES" both came from the faulty
  correction. The raw NH3-RA values at the two pairs far from strong peaks stand on their
  own: 41.586 min FLD 0.092 vs 1.29 expected; 44.492 min 0.032 vs 0.236.
* Tests: 69 passed.

## 2026-11-15 (late, 5): per-family tolerances from decoys

* Run 7 (dimer fix, trace-based FLD peaks): 390 species. Decoy chance share by relation
  family at 10 ppm: adduct 497 / 30.5 (6.1%), isotope 47 / 0.5 (1.1%), in-source fragment
  56 / 24.8 (44.2%), dimer 103 / 10.2 (10.0%). In-source fragment grouping at 10 ppm is close
  to half chance.
* FLD tail shape could not be measured: no FLD peak in this dense trace is isolated within
  2.5 min on either side, so the fixed 0.3 min clearance was used (FLD_tail nan). NH3-RA
  verdict returns to run 5 (FF 2.47, 6 pairs). Decision: stop changing the fluorescence test
  on this run. NH3-RA stays classed as "other end group" (conservative). Status: MS2 Y1 223.128
  and ratio/shift consistency support it; fluorescence inconclusive (the two pairs far from
  strong peaks read 7% and 13% of expected; the rest sit on tails).
* Added decoy-calibrated tolerances: each absorption records (family, ppm error) in target
  and decoy runs; per family, the largest ppm cutoff with decoy/target <= 5% is used for the
  final grouping, and the chance share is re-estimated after. Lone 1+ re-reads are their own
  family. This is target-decoy FDR control on the cleaning step, ahead of composition q-values.
* Tests: 71 passed.

## 2026-11-15 (late, 6): relation score uses mass and retention time

* Run 8 (ppm-only family tolerances): adduct 5.81 ppm, isotope 7.53, in-source fragment 0
  (off), dimer 7.32, re-read 1.25. Final chance share 7.5% (target 5%); unassigned 13.2%.
* Real ions were cut: 1524.0330 as 2+ = A3S3 2-AB 2Na M+3 (0.6 ppm); 864.3259 as 3+ = A3S2
  NH3-RA M+1 (2.2 ppm, same RT as 1002.7067); 1355.5004 (2+) and 904.0043 (3+) = A3S3 - NeuAc
  M+1 (2.4 and 0.2 ppm). Mass error alone cannot separate them from chance among about 200
  relations.
* Score is now max(ppm/10, |dRT|/0.25 min). Source-formed ions co-elute exactly with their
  parent; chance matches spread over the time window. Cutoffs per family are set on this
  score by the decoys as before.
* Open: cutoffs are chosen on the first grouping pass, so the final chance share can exceed
  the target (7.5% vs 5% in run 8). Report the achieved value; iterate if it stays high.
* Tests: 71 passed.

## 2026-11-15 (late, 7): run 9, chance share under target

* Run 9 (score = max(ppm/10, dRT/0.25)): cutoffs adduct 0.822 (8.2 ppm, 0.206 min), isotope
  0.869, dimer 0.755, re-read 0.600 (6.0 ppm, 0.150 min), in-source fragment 0 (off).
  Final: 470 species, 593 absorptions (48.1% of intensity), decoy mean 27.5, estimated
  chance share 4.6% (target 5%). Shares: labelled 21.7%, other end group 7.2%, side-product
  7.7%, ISF 3.1% (oxonium and candidate-level ISF only), adduct/isotope 0.2%, adduct ion
  45.5%, dimer 2.6%, ambiguous 0.2%, unassigned 11.9%.
* Series verdicts unchanged: C3H9N-RA SERIES (ratio 0.416, spread 0.035, FF 0.19 over 5
  pairs); NH3-RA not a series on fluorescence (FF 2.57), classed as other end group.

**Next session**
* In-source fragments are still off: the family pools 10 losses x 3 isotope errors, so
  decoy matches are dense. Real ones are in the unassigned list (1355.5004 2+ and 904.0043
  3+ = A3S3 2-AB - NeuAc M+1; dRT 0.095 and 0.047 min). Try sub-families (sialic acid losses
  vs Hex/HexNAc/dHex/H2O, which also match biosynthetic neighbours) with their own cutoffs.
* 1524.0330 (1+, 36.742 min) = A3S3 2-AB 2Na M+3 as 2+ (0.6 ppm, dRT 0.048 min) yet still
  unassigned. Hypothesis: not a lone feature (grouped in pass 1 with a partner), so it is never
  re-read. Checked: feature 814, species 38, form H, class unassigned; no 762.5 partner. Still
  to check: other members of species 38 (e.g. a 3+ at m/z 508.7), and the RT of the A3S3
  2-AB parent species, since the re-read cutoff includes dRT (0.150 min).
* Recurring +217.88 / +212.87 / +202.92 / +195.90 deltas on 2-AB parents: inspect isotope
  patterns (37Cl, 41K) before naming anything.
* Then composition decoys and q-values (go/no-go condition 3).

## 2026-11-15 (late, 8): two grouping bugs found from the 1524.0330 check

* Species 38 = 1524.0330 (1+) plus feature 891 (1590.9753, 2+) labelled
  "dimer:2M+3K+1NH4 M+3" of that 1+ ion, a likely chance match on an unidentified parent.
  Because 891 was absorbed first, 1524.0330 no longer counted as lone and was never re-read
  as the 2Na M+3 salt of A3S3 2-AB (0.6 ppm, dRT 0.05 min).
* Second bug in the same table: when a species was absorbed, every member took the new
  relation as its form, so ions it had absorbed lost their own relation (e.g. 2015.3848 1+
  shown as an A3S3 dimer, which is impossible at that mass).
* Fixes: "lone" counts pass-1 members only; dimers need measured charges on both the
  candidate and the parent's own features; absorbed members keep their own relation as
  "<own> via <species relation>". Test added that fails on the old code.
* Tests: 72 passed. Re-run needed: dimer counts and the family cutoffs will change.

## 2026-11-15 (late, 9): run 10 after the grouping fixes

* 382 species at 10 ppm. Families (target / decoy / chance): adduct 359 / 21.8 / 6.1%,
  isotope 39 / 0.2 / 0.6%, isf 52 / 23.5 / 45.2% (off), dimer 101 / 8.0 / 7.9%, re-read
  160 / 12.8 / 8.0%. Cutoffs: adduct 0.822, isotope 0.869, dimer 0.755, re-read 0.619.
  Final: 460 species, 603 absorptions (48.9% of intensity), chance share 4.6%.
* 1524.0330 now absorbed (re-reads rose from 101 to 160 once absorbed members stopped
  blocking the lone check). Dimer class barely changed (100 features, 2.7%): check its
  members by charge next session before trusting it.
* Shares: labelled 21.7%, other end group 7.2%, side-product 7.7%, ISF 2.9%, adduct/isotope
  0.4%, adduct ion 46.1%, dimer 2.7%, ambiguous 0.2%, unassigned 11.1%.
* Next: sialic-acid loss sub-family for in-source fragments (1355.5004, 904.0043 still
  unassigned); dimer member check; +217.88 delta isotope patterns; then composition decoys
  and q-values.

## 2026-11-20: dimer check, in-source fragment sub-families

* Dimer ions from run 10 by charge: z=1 2, z=2 7, z=3 66, z=4 25. Of the first 39 listed,
  33 are dimers of the two most intense species (species 0 = A3S3 2-AB, 2-AB at 36.6 to
  37.0 min; species 1 = A3S2 2-AB at 31.6 to 31.9 min) and 3 are dimers of unassigned
  species with no composition. Dimer formation scales with the square of concentration, so
  concentration in the two strongest glycans is the expected pattern; chance matches would
  scatter across species. 3+ dimers cannot coincide with any monomer charge state; 4+ dimers
  carrying an odd number of Na/K cannot either. Class kept.
* Chained forms ("... via 1Na") reach 5 to 6 exchanges in total; covered by the decoy shift,
  but report the count of chained dimers separately in the paper.
* In-source fragment family split: sialic acid losses (NeuAc, NeuGc, 2NeuAc, Hex+NeuAc,
  NeuAc+H2O) vs other losses (Hex, HexNAc, dHex, Hex+HexNAc, H2O), each with its own decoy
  cutoff. Tests: 73 passed.

## 2026-11-20 (2): decoy design fault, fixed

* Run 11 (ISF split): isf_sia 32 target / 22.5 decoy (70.3%), isf_other 20 / 1.0 (5.0%,
  cutoff 0.915). Final chance 4.5%, unassigned 10.9%; 1355.5004 and 904.0043 still unassigned.
* 22.5 decoys from 15 sialic-loss offsets, against 21.8 from about 200 adduct offsets, is not
  a chance rate. Cause: every family was shifted at once, so no feature was absorbed as an
  adduct in decoy runs; features that real adducts claim in the target run stayed free and
  were matched by families tested later. Late families (ISF, re-read) had inflated decoy
  counts; earlier per-family cutoffs are biased low for them. The pooled estimate was
  conservative.
* Fix: one family shifted at a time, the others real, so the decoy sees the target's
  candidate pool. Final chance share = sum of per-family decoy counts over target absorptions.
  Grouping now runs 1 + 24 + 1 + 24 times. Tests: 74 passed.

## 2026-11-20 (3): run 12, per-family decoys

* Families (target / decoy / chance -> cutoff): adduct 359 / 11.0 / 3.1% -> 0.998
  (10.0 ppm, 0.250 min); isotope 39 / 0.2 / 0.6% -> 0.869; isf_sia 32 / 9.0 / 28.1% -> 0.217
  (2.2 ppm, 0.054 min); isf_other 20 / 0.2 / 1.2% -> 0.915; dimer 101 / 6.5 / 6.4% -> 0.857;
  re-read 160 / 10.8 / 6.7% -> 0.619 (6.2 ppm, 0.155 min).
* With one family shifted at a time, the adduct decoy count halved (21.8 -> 11.0) and isf_sia
  fell from 22.5 to 9.0, confirming the pool bias.
* Final: 424 species, 639 absorptions (51.2% of intensity), per-family decoy sum 23.5,
  estimated chance share 3.7%. Shares: labelled 21.4%, other end group 6.9%, side-product
  7.7%, ISF 4.6%, adduct/isotope 0.1%, adduct ion 46.1%, dimer 2.9%, ambiguous 0.1%,
  unassigned 10.1%. 1355.5004 and 904.0043 now absorbed as A3S3 - NeuAc.
* Grouping step settled for this run: every tolerance set by decoys, chance share 3.7%.
* Next: composition decoys and q-values (go/no-go condition 3); +217.88 delta isotope
  patterns; second dataset.

## 2026-11-20 (4): composition q-values

* Literature check on decoys for MS1 formula assignment: JUMPm (Wang et al., J. Proteome Res.
  2018, 17, 2328-2334, doi:10.1021/acs.jproteome.8b00019) adds odd numbers of H (octet-rule
  violation; +1H, and +3H to +9H tested); pySM (Palmer et al., Nat. Methods 2017,
  doi:10.1038/nmeth.4072) uses implausible adducts. Odd-H decoys keep the mass defect of CHNO
  molecules, which fractional shifts do not; glycans occupy a narrow mass-defect band, so a
  fractional-shift decoy would under-sample chance matches and make q-values optimistic.
  (Same question applies to the grouping decoys; to check.)
* New module fdr.py: decoy libraries target +/- 3, 5, 7, 9 H (decoys within the search
  tolerance of any target removed), separate-search FDR, monotone q-values, and an
  exchangeability check (target vs decoy match counts at 15-30 ppm, where true matches are
  rare; ratio 1 expected).
* census_run.py: q-value per species after grouping; counts and intensity shares at q <= 0.05
  and 0.01; class shares split at q = 0.05; species_target_ppm and species_q columns in the TSV.
* Tests: 77 passed (simulated data: q <= 0.05 gives observed FDR < 10% and > 80% recall;
  exchangeability ratio within 0.8 to 1.25).

## 2026-11-20 (5): first composition q-values on fetuin

* 1568 target masses; 8 odd-H libraries, 1400 of 12544 decoys removed (within 10 ppm of a
  target). Exchangeability at 15-30 ppm: target 18, decoy mean 10.0, ratio 1.80.
* 97 of 424 species match a target (85.1% of feature intensity); q <= 0.05: 73 species
  (82.9%); q <= 0.01: 3 species (0.3%).
* Class split at q = 0.05 (species intensity incl. absorbed ions): labelled glycan 50.5% vs
  0.2%; other end group 13.7 vs 1.9; side-product 17.9 vs 0.0; ISF 0.8 vs 2.3; unassigned
  0 vs 12.6.
* Faults and reading:
  - Removing decoys thinned the libraries by 11% without correction (optimistic). Fixed:
    decoy counts scaled by target size / decoy library size.
  - Ratio 1.80 on 18 vs 10 counts. Either the decoys under-sample chance matches, or true
    glycans with poor mass accuracy fall in 15-30 ppm. Added a listing of the band species
    to tell these apart.
  - q <= 0.01 is nearly unreachable: with about 0.5 target masses per Da and ~330 non-glycan
    species, chance matches within 1-2 ppm occur in every decoy library. Accurate mass alone
    has an FDR floor of a few percent at this search-space size. Other evidence (isotope fit,
    retention, series, MS2) is needed for 1%. Paper point, not a bug.
* Tests: 78 passed.

## 2026-11-20 (6): scaled decoys, band species, recalibration

* With decoy counts scaled for removed decoys: exchangeability 18 vs 11.4 (ratio 1.58);
  q <= 0.05: 68 species, 70.0% of intensity; labelled glycan class 37.6% at q <= 0.05 vs
  13.0% above.
* Band (15-30 ppm) species are not fetuin glycans with poor accuracy: assignments such as
  Hex8HexNAc6NeuGc1(C3H9N-RA) and Hex9HexNAc6dHex1(C3H9N-RA); masses near 2883 to 2884 Da
  recur at 32.7, 44.3 and 44.6 min (1442.5236 2+ is among the strongest unassigned). A
  structured unknown family repeated at several retention times raises variance of the band
  count; 18 vs 11.4 does not establish a decoy bias on one run. Re-test across datasets.
* Losing 13% of intensity from labelled-glycan species above q = 0.05 points to the score:
  ppm error alone ranks an intense glycan at 6 ppm below a weak unknown at 1 ppm. First fix:
  mass recalibration (Theil-Sen, linear in mass) on anchor species seen in 2+ charge states
  within 10 ppm; composition assignment and q-values on recalibrated masses; raw q kept for
  comparison; strongest matched species printed with raw and recalibrated errors.
* Tests: 79 passed.

## 2026-11-20 (7): recalibration result

* 21 anchors; offset +1.68 ppm at 2 kDa, slope -0.05 ppm/kDa; anchor |error| median
  1.68 -> 0.32 ppm. Major fetuin glycans now within 1 ppm.
* q <= 0.05: 56 species, 81.3% of intensity (raw: 68, 70.0%); q <= 0.01: 7 species, 14.5%.
  Labelled-glycan species 50.0% at q <= 0.05 vs 0.6% above (13.0% before recalibration).
* q of the top glycans clusters at 0.012: one scaled decoy hit (0.14) over about 12 targets
  at sub-ppm errors. q <= 0.01 is limited by decoy count granularity on one run.
* Exchangeability 17 vs 12.0 (1.42). go_no_go.md updated: condition 3 design done,
  exchangeability not yet shown.

## 2026-11-20 (8): FLD validation built

* New module validate.py: FLD windows valley to valley around each species apex (FLD clock =
  MS time - lag), straight-line baseline, area above it; species in one FLD peak share it.
  Agreement measures: total variation distance between MS and FLD share vectors, and slope of
  log10(MS share / FLD share) against sialic acid count.
* census_run.py: for 2-AB labelled-glycan species with q <= 0.05 and one live match, compares
  three MS measures with FLD: strongest single ion, protonated charge states, all ions
  assigned to the species (salts, isotope picks, fragments, dimers). fld_validation.tsv.
* Prediction: if cleaning is right, "all assigned ions" has the smallest TV distance and the
  flattest sialic acid slope. Known limits: MS response still differs by structure; dimer ions
  are counted once though they carry two molecules; weak side-product fluorescence can sit in
  a window.
* Tests: 82 passed.

## 2026-11-20 (9): first FLD validation result, controls added

* 21 confident 2-AB glycans (q <= 0.05) in 13 FLD peaks. TV distance to FLD shares:
  strongest ion 0.140, protonated ions 0.092, all assigned ions 0.055. Slope of
  log10(MS/FLD) per sialic acid: -0.026, +0.006, +0.052.
* Supports cleaning on the distance measure (all assigned ions 40% closer than protonated).
  The slope prediction failed: protonated ions were already flat and all assigned ions
  over-weight sialylated glycans (+0.052 per sialic acid, about 13%). Sialic acid salts add
  more ions to highly sialylated species; whether this is over-absorption or a real
  ionization difference is open.
* Shared FLD peaks to inspect: 36.73 min (A3S3 with a Hex5HexNAc4NeuAc2 assignment) and
  23.60 min (A2S2 with Hex8HexNAc4NeuAc2; MS share 0.124-0.128 vs FLD 0.081).
* Controls added: bootstrap 95% interval over FLD peaks for TV(protonated) - TV(all), and a
  decoy-grouping control (species built with every relation shifted, so absorbed ions are
  chance) that must do worse than real grouping. Tests: 83 passed.

## 2026-11-20 (10): FLD controls, run 1

* TV(protonated) - TV(all assigned) = +0.037, 95% bootstrap over 13 peaks +0.002 to +0.086.
  Decoy-grouped ions TV 0.091 (protonated 0.092): chance relations absorb almost nothing, so
  this control only repeats the protonated comparison; it does not test whether adding the
  same signal to the wrong peaks would help as much.
* Added a shuffle control: the extra signal per peak (all assigned minus protonated) is moved
  to random peaks 5000 times; one-sided p = fraction of shuffles at least as close to FLD.
* Window note: several FLD windows run the full +/-1 min from the apex (e.g. 35.741-37.728),
  so valleys were not found within 1 min and neighbouring peaks may share a window.
* Status: support is positive but marginal on one run (lower bound +0.002). Needs more runs
  with FLD before it can be claimed. Tests: 84 passed.

## 2026-11-20 (11): shuffle control result

* Extra signal (all assigned minus protonated) moved to random peaks: median TV 0.389 vs
  0.055 as assigned; p = 0.0002 (1/5001, no shuffle as close; the smallest p this test can
  give with 5000 shuffles).
* Reading: two nulls bracket the result. Random placement of the extra signal (shuffle) is an
  easy null, because the extra signal is large and misplacing it distorts the profile badly
  (0.389, worse than protonated ions alone). Placement proportional to each peak's
  protonated signal leaves shares unchanged, i.e. TV = protonated 0.092; against that null the
  gain is +0.037 (95% bootstrap +0.002 to +0.086). Claim for one run: the assigned ions go to
  the right peaks (strong evidence), and they improve agreement with FLD beyond what scaling
  protonated signal gives (marginal evidence).

## 2026-11-23: second run, fetuin on Thermo Orbitrap

* IgG Agilent run ruled out: in MassHunter data, MSPeak.bin holds (m/z, intensity) pairs
  only; scan offsets, retention times and MS level are in MSScan.bin, absent from the deposit
  (checked in rainbow 1.5.5 masshunter.py). Retention times cannot be recovered.
* Fetuin Thermo .raw (Zenodo 4705546, 601,751,870 bytes) converted on the cluster with
  ThermoRawFileParser 1.4.5 (bioconda, mono 6.12.0.199 from conda-forge; Miniforge3/24.11.3-0
  module): indexed mzML, peak picking on, metadata JSON; 44,946 scans, 0 errors, 0 warnings.
* census_run.py reads .mzML input (MS1 in the time window; no FLD, so FLD steps are skipped).
  Tests: 85 passed.

## 2026-11-23 (2): grouping speed, stage log, batch job

* Orbitrap fetuin census (window 10-70 min, noise 3000) still running after 40 min on the
  login node at full CPU, 0.95 GB. Cause: group_species compared every feature with every
  other in Python loops (pass 1) and tested ~380 relations one at a time per species pair
  (pass 2), and the decoy calibration repeats grouping about 50 times.
* Rewrote group_species: candidates found through a retention-time index (window widened by
  1e-9 min, exact test kept), relations tested as arrays, intensities kept in a running
  table. The loop version is frozen in tests/_ref and an equivalence test compares species,
  ion forms and absorption records on 24 synthetic cases (6 seeds x 4 settings: plain,
  all-family decoy, single-family decoy, family cutoffs). 2,568 synthetic features: 5.19 s ->
  0.45 s, identical species.
* census_run.py prints stage times to stderr and flushes output lines; scripts/slurm/
  census.sbatch runs a census as a Sapelo2 batch job (partition batch, 8 GB, 12 h).
* Tests: 109 passed.

## 2026-11-23 (3): Orbitrap fetuin census, job 50515340

* 1880 MS1 scans (10-70 min) -> 8103 features -> 2778 species; run time 6.6 min on a compute
  node. Relation decoys: adduct 14.3%, isotope 28.2%, isf_sia 98.6%, isf_other 16.8%, dimer
  54.1%, re-read 39.9% chance at full width; after cutoffs 43.2% chance share overall.
  Unassigned 92.6% of intensity; one species at q <= 0.05.
* Strongest features (654.3154 3+, 635.3317 2+, 840.4513 3+, 865.6773 4+ with 1153.8997 3+)
  do not look like released glycans. With the method name (AB_22Apr20_GYPeptideID_100min),
  MS2 precursor charges 2-6 and A3S3 2-AB 2+ at about 1e-4 of the top features, the file may
  be a fetuin glycopeptide run. Hypothesis only; the Zenodo title says released glycans on both
  instruments. Test: scripts/ms2_mzml_check.py (share of HexNAc-oxonium MS2 that also show the
  2-AB Y1 ion 342.1660).
* Reading if confirmed: the decoys refused to certify relations on non-glycan-dominated data
  (a negative control for the cleaning step), and the run is out of scope for the released-
  glycan census.
* Bug: recalibration ran on 1 anchor (+9.01 ppm) and that anchor then scored q = 0 against its
  own correction. Fixed: at least 5 anchors, otherwise no correction. Tests: 110 passed.

## 2026-11-23 (4): Orbitrap file is not released glycans

* ms2_mzml_check.py: 38,256 MS2, 22,922 with low mass recorded. At 20 ppm: HexNAc oxonium in
  8,244; HexHexNAc 6,529; NeuAc 5,462; 2-AB Y1 342.1660 in 182; oxonium-positive with Y1: 49 of
  8,244 (0.6%). Oxonium-positive precursor charges: 2+ 1,396; 3+ 2,353; 4+ 2,006; 5+ 1,752;
  6+ 737. At 0.3 Da (looser): 953 of 12,149 (7.8%).
* Reading: glycan-containing spectra are plentiful, but almost none carry the labelled reducing
  end, and most precursors are 3+ to 6+. Consistent with glycopeptides (the GYPeptideID method),
  not released 2-AB glycans. Excluded from the census; catalog note updated. A positive control
  (share of 342.166 in oxonium-positive MS2 of the Agilent released-glycan run) would make the
  test quantitative; to do.
* Second FLD run still needed: next candidates PXD077477 and PXD078897 (Thermo; FLD in the
  raw files unverified), then GlycoPOST and MassIVE searches.

## 2026-11-23 (5): Thermo detector lister works

* tools/thermo_channels built on the cluster (mcs from the trfp environment, netstandard facade
  referenced). Fetuin Orbitrap .raw: 1 MS device; 4 analog devices, all from a Dionex
  NCS-3500RS nano pump (pressure and flow channels); 1 MS analog device with channel "UV 214"
  (volts); no UV, PDA or fluorescence device. A nano-LC run with 214 nm UV fits the
  glycopeptide reading; no FLD ground truth in this file.

## 2026-11-23 (6): second FLD run found (PXD077477)

* PXD077477 (Moon, BI-NEX; interferon-beta R27T, PNGase F): three released-glycan .raw files
  (2-AB 40C 600-2500; procainamide 40C 600-2500; procainamide 40C); the rest are peptide maps.
  Downloaded 20231212_R27T_2AB_40C_600-2500.raw over HTTPS, 331,967,983 bytes (matches PRIDE).
* Detectors (tools/thermo_channels): MS; Dionex DGP-3600RS pump pressures; Dionex FLD-3400RS
  with UV-type channel Emission_1 (28,501 points, 0-95 min) and analog FLD_FlowCell; TCC-3200
  oven and cooler temperatures. SDRF: R27T_IFNB_PNGaseF_2AB_glycan, technical replicate 1.
* census_run.py: --fld-csv/--fld-column read an exported trace; --lag auto estimates the
  FLD-to-MS delay by cross-correlation with the MS1 TIC (align.estimate_lag, +/-2 min).
  New io_traces.read_trace_csv (a row with an empty value used to desynchronise time and
  value lists; caught by its test). Tests: 111 passed.

## 2026-11-23 (7): PXD077477 2-AB run inspected

* Traces exported (FLD Emission_1 28,501 points, 0-95 min). Lister crashed on the empty
  "Other" device (scans -1); fixed to skip devices without scans. mzML: 9,356 scans
  (9,201 MS1, 155 MS2), 0 errors.
* FLD: injection front 1.33e7 at 0-5 min, baseline 2.6e3-6.6e3, glycan peaks 25-75 min
  (max 3.7e4-1.6e5 per 5-min bin). MS1 peak intensities low (percentiles 1/10/50/90/99:
  722/855/1200/1752/2705) and the MS1 TIC nearly flat 0-65 min (2.2e8-3.4e8 per 5 min), so
  background dominates the TIC.
* --lag auto now aligns FLD with a glycan-targeted ion current (summed MS1 intensity within
  10 ppm of candidate labelled-glycan m/z, 1+ to 3+), and prints the TIC correlation for
  comparison. Tests: 112 passed.

## 2026-11-23 (8): PXD077477 2-AB census, job 50516575

* 5,429 MS1 scans (22-78 min), noise 1000 -> 96 features -> 47 species; relation decoys all
  0.0 (too few features to calibrate); recalibration on 8 anchors (+0.57 ppm, anchors 0.48 ->
  0.16 ppm). 33 of 47 species at q <= 0.05 (79.8% of intensity); 25 at q <= 0.01 (71.8%).
  Lag from glycan ion current -0.010 min (r 0.560; TIC r 0.299).
* FLD validation, 6 glycans in 6 peaks: TV strongest ion 0.234, protonated 0.330, all ions
  0.266; difference +0.064 (95% -0.081 to +0.184); shuffle p = 0.27. Inconclusive at n = 6.
  Sialic acid slope: protonated -0.233, all ions -0.127 (cleaning flattens it here; in the
  fetuin run it overshot to +0.052).
* Finding: the C3H9N-RA and NH3-RA end groups give identical formulas through
  NeuGc + C3H9N - O = HexNAc + dHex + NH3 - O (C14H26N2O8). The strongest species,
  1787.6822 (1+, 38.17 and 40.02 min), 2078.7786 and 2369.8735 differ by NeuAc
  (291.0964, 291.0949) and read as the NH3-RA forms of FA2, A2G2S1F and A2G2S2F, the 2-AB
  series of this protein. A second lab's data (Korean lab, IFN-beta) showing the +1.0316 Da
  series supports the amino-alditol hypothesis. Proposed mechanism: PNGase F glycosylamine
  reduced by NaCNBH3 during labelling. Precedent for the product class: Figl and Altmann,
  Proteomics 2018 (doi:10.1002/pmic.201700330), under reductive alkaline release.
* New: resolve_by_label_support flags isomeric readings whose composition has no labelled
  partner in the run. Tests: 113 passed.
* Feature count too low (96): MS1 intensities sit near the floor (median 1200); rerun with
  noise 500.

## 2026-11-23 (9): reruns at commit 516dc67

* PXD077477 2-AB, noise 500 (job 50516741): 185 features -> 92 species; relation chance
  1.9%; 12 species resolved by labelled-glycan support; 34 of 92 species at q <= 0.05 (60.8%).
  Feature intensity: labelled glycan 7.0%, other end group 26.6%, adduct ions 31.3%, dimer
  3.0%, ambiguous 4.2%, unassigned 26.2%. NH3-RA forms outweigh 2-AB forms in MS signal; not
  a molar statement (primary amine vs 2-AB amide ionize differently; no FLD for NH3-RA).
* Retention offsets 2-AB -> NH3-RA: FA2 26.22 -> 38.17 (+12.0); A2G2S1F 32.04 -> 42.41-44.68;
  A2G2S2F 37.62 -> 47.01 / 48.51. Series test n = 0 because max_shift was 6 min (set on the
  fetuin gradient). Rerun with --max-shift 15.
* FA2 NH3-RA form shows two peaks (38.17, 40.01 min) though FA2 has no linkage isomers.
  Test with MS2: Y1 amino-alditol + Fuc 369.1867 (core-fucosylated reading) vs Y1 C3H9N tag
  265.1758 (other reading); scripts/ms2_precursor_ions.py.
* FLD validation, 8 glycans in 8 peaks: TV strongest 0.262, protonated 0.352, all ions 0.275
  (difference +0.078, 95% -0.108 to +0.190; shuffle p = 0.19). Inconclusive.
* Fetuin rerun (job 50516755): unchanged except 3 species resolved by support; ambiguous
  0.1% -> 0.0%.

## 2026-11-23 (10): MS2 supports the amino-alditol reading in PXD077477

* PXD077477 MS2 are HCD with a low-resolution readout (e.g. HexNAc oxonium at 203.86-203.93,
  HexHexNAc at 365.90-366.02). At 20 ppm nothing matched; at +/-1000 ppm (about +/-0.3 Da):
  2-AB FA2 control shows Y1 2-AB 342 (0.148) and 488 (0.071), no 223/369; 2078.78 and
  2369.87 (8 spectra) show 223.13 (0.076-0.106) and 369.19 (0.049-0.130), 265 at most 0.012,
  342 at most 0.004. Written up in docs/findings/2026-11-23_amino_alditol_two_labs.md.

## 2026-11-23 (11): NH3-RA series passes in PXD077477 (job 50517166)

* With --max-shift 15: NH3-RA vs 2-AB n = 5, median ratio 1.817 (pairs 0.910-8.616), MAD
  0.074, shift +9.40 min, fluorescence fraction 0.09 (5 clear pairs; tail shape from 3
  isolated FLD peaks) -> SERIES. 8 species resolved by labelled-glycan support. Findings doc
  updated. Evidence in this run: mass (<0.5 ppm), retention offset, no fluorescence, MS2 Y1.
* Results now copied to the user's PC with scp via xfer.gacrc.uga.edu.

## 2026-11-23 (12): literature, full texts

* Wang et al. J Proteomics 2018 (doi:10.1016/j.jprot.2018.06.002): glycosylamine -> open-ring
  imine -> NaBH3CN -> 1-amino-alditol; also ammonium acetate + NaBH3CN at 70 C.
* Figl and Altmann, Proteomics 2018: fetuin trisialo 1-amino-1-deoxy-glycitol at m/z 961.02
  (3+), the same ion as the fetuin census species.
* Cosenza et al. ARKIVOC 2011: Amadori route to epimeric aminoalditols in acetic acid; a
  hypothesis for the paired NH3-RA peaks.
* Moon et al. IJMS 2026 (PXD077477): glycans dried after EB10 clean-up and labelled with Ludger
  kits; no hydrolysis step stated.
* The IgG .d zip uploaded again is the deposit already examined (no MSScan files); not used.

## 2026-11-23 (13): PXD077477 procainamide runs (jobs 50517803, 50517804)

* 20231212_R27T_PROC_40C_600-2500: 444 features -> 198 species; relation chance 1.1%;
  recalibration on 12 anchors (0.41 -> 0.43 ppm). 69 species at q <= 0.05 (82.6% of
  intensity). Lag -0.008 min (r 0.611 glycan current; TIC r 0.736 here). Labelled glycan
  55.4% of feature intensity, adduct ions 27.1%, unassigned 10.0%.
  FLD validation: 53 glycans in 38 peaks. TV strongest 0.346, protonated 0.361, all ions
  0.295; difference +0.066 (95% +0.027 to +0.111); shuffle p = 0.0028. Sialic slope
  -0.400 -> -0.340.
* 20231120_R27T_PROC_40C: 585 features -> 221 species; relation chance 5.1% (isf_sia off,
  55.6% chance); recalibration on 17 anchors (0.67 -> 0.28 ppm); 91 species at q <= 0.05
  (76.6%). FLD validation: 53 glycans in 35 peaks. TV 0.319 / 0.355 / 0.299; difference
  +0.056 (95% +0.025 to +0.101); shuffle p = 0.018. Sialic slope -0.279 -> -0.211.
* FLD validation across runs, TV(protonated) - TV(all assigned):
  fetuin 2-AB +0.037 (+0.002, +0.085), p 0.0002, 13 peaks;
  IFN-beta 2-AB +0.078 (-0.108, +0.190), p 0.19, 8 peaks;
  IFN-beta ProA a +0.066 (+0.027, +0.111), p 0.0028, 38 peaks;
  IFN-beta ProA b +0.056 (+0.025, +0.101), p 0.018, 35 peaks.
  Same sign in 4 of 4; interval above zero in 3 of 4. Residual MS-vs-FLD distance after
  cleaning stays large for ProA (about 0.30): cleaning reduces, does not remove, MS bias.
  Sialic acid trend: fetuin +0.052 after cleaning; IFN-beta ProA -0.34 and -0.21
  (sialylated glycans under-represented in MS); direction depends on run.
* NH3-RA vs ProA: run a n = 7, ratio 0.072, MAD 0.102, shift +8.49 min, FLD fraction 0.29
  (1 clear pair); run b n = 15, ratio 0.173, MAD 0.108, shift +8.22 min, FLD fraction 0.37
  (7 clear pairs). Both "not a series" only because MAD exceeds the preset 0.10. Threshold
  not changed after seeing data. Form present under procainamide with a consistent shift, so
  it does not depend on the 2-AB reagent. Ratio to the label form is much lower with ProA
  (0.07-0.17) than with 2-AB (1.8): ProA carries a tertiary amine and ionizes far better.
* Exchangeability 3.13 and 2.95 in ProA runs (24 and 23 target vs 7.7 and 7.8 decoy in
  15-30 ppm). The band holds an intense series 2955.15 / 3101.22 / 3392.32 / 3683.41
  (NeuAc steps) about +17 to +19 ppm from C3H9N-RA readings, at several retention times; a
  real unexplained species family, not chance. Open.

## 2026-11-23 (14): FLD validation figure

* scripts/fig_fld_validation.py -> docs/figures/fig_fld_validation.{pdf,png,svg} (7.0 in wide,
  600 dpi PNG, fonts embedded). Panels A-D: MS share vs FLD share per FLD peak (sqrt scale),
  protonated vs all assigned ions; panel E: TV difference with 95% bootstrap intervals.
  Colours #2a78d6 / #eb6834 checked with the dataviz palette validator (light surface: all
  checks pass; CVD dE 24.7).
* Input tables copied into data/results/fld_validation/ (four runs). Bootstrap values
  reproduce the census logs exactly. Shuffle p cannot be recomputed from shares (the census
  shuffles raw intensities), so the figure omits it; census_run.py now also writes fld_area,
  ms_protonated and ms_all to fld_validation.tsv.

## 2026-11-25: go/no-go update; RapiFluor-MS label

* go_no_go.md: status of conditions 1-3 with the four FLD runs; recommendation GO for
  Phase 2. Condition 1 met as written (3 references, 2 labels, but 2 labs); condition 3 design
  done, exchangeability open (ProA ratio about 3 from one real unexplained family).
* chemistry: RFMS label. Waters: +312.1586 Da on the glycosylamine (C17H20N4O2), so net vs the
  free glycan C17H21N5O, +311.1746 Da. ReducingEndLabel gains net_formula for labels not
  added by reductive amination. census_run --label RFMS. Tests: 114 passed.
* Prediction for PXD078897: no reductant in RFMS labelling, so the amino-alditol series should
  be absent or weak.

## 2026-11-26: PXD078897 has no FLD in the checked file

* 71 raw files; groups MS113 (aflibercept RFMS glycans, noSPE, 40/60/80 C, 30/90/240 min),
  MS119/MS137 "Joined" (deglycosylated peptides + glycans), DD033 (glycans, additives).
  MS113 30minGr 40C 02 downloaded (239,058,686 bytes, matches PRIDE): no FLD channel.
  Condition 1 third lab still open. Run used for the RFMS amino-alditol test (MS only).

## 2026-11-27: RFMS control for the amino-alditol series (job 50561880)

* PXD078897 MS113 aflibercept RFMS run, commit a05159c. 86 of 404 species at q <= 0.05
  (52.4% of feature intensity); recalibration on 31 anchors, median |error| 0.84 -> 0.28 ppm.
* NH3-RA vs RFMS: n=0. C3H9N-RA vs RFMS: n=0. Free vs RFMS: n=2, ratio 0.002, not a series.
* Fits the reduction mechanism (no reductant in RFMS). Weak as a control: lab, protein and
  label all differ from the 2-AB and procainamide runs. Needs one lab with both chemistries.
* Unassigned m/z 313.1659 (1+, 3.0e9) = [C17H20N4O2 + H]+, the RFMS tag formula; likely
  reagent-derived. Candidate for a reagent-ion class.
* Exchangeability ratio 1.93 here (25 target vs 13.0 decoy in the 15-30 ppm band), so the
  composition q-values in this run may be optimistic; same open item as the ProA runs.
* Strongest unassigned ion m/z 1122.9398 (2+, 23.3 min, 5.9e9; neutral 2243.8650 if [M+2H])
  is not explained yet.
* Log saved to data/results/census_logs/.

* Third-lab candidate found by GlycoPOST search (cloud browser; "HILIC" returns 73 entries):
  GPST000705, Garozzo lab (CNR Catania), RFMS kit, Vanquish FLD in series with an Orbitrap
  Exploris 120, BEH Glycan Amide, two public Thermo raw files (doi:10.3390/biom16060760).
  Added to the catalog. Gives a second RFMS amino-alditol check and, if the FLD channel is in
  the raw file, a third-lab FLD validation.

## 2026-11-27 (2): GPST000705 first pass (jobs 50614263 ctr, 50614264 Ring14), window 1-40 min

* Not usable as run. Unretained material at 2.4-2.8 min dominates: 95.6% (ctr) and 90.0% (Ring14)
  of feature intensity is unassigned, most of it co-eluting at 2.66 / 2.75 min
  (e.g. m/z 737.2831 2+ at 1.7e10).
* Consequences: ctr has 0 species at q <= 0.05 (the void species flood the decoy competition);
  Ring14 has 22. The lag estimate (+0.60 / +0.67 min, r 0.50 / 0.47) is fitted against a
  glycan ion current that includes void-region false matches.
* Ring14 FLD validation (16 glycans, 15 peaks) gives TV 0.70 with peak-to-species matches that
  do not look right: MS has Hex3HexNAc4dHex1 (G0F) at 16.43 min as the largest MS share (0.383),
  but the FLD peak it is paired with (15.785 min) has FLD share 0.000. Lag is probably wrong.
* NH3-RA vs RFMS n=0 in both runs; provisional until the rerun.
* Next: rerun with --window 8 40 (labelled glycans elute 15.8-30 min) and read the FLD peak
  times directly to check the lag by hand (G0F, G1F isomers, G2F).

## 2026-11-28: GPST000705 clean runs (window 8-40 min)

* Auto lag with the void excluded: +0.261 min (ctr, job 50615134, r 0.879) and +0.236 min
  (Ring14, job 50615135, r 0.883), matching the hand-matched medians +0.253 and +0.243. The
  auto-lag estimator works once the void is outside the window. Both auto-lag logs end after
  the class tables with no FLD block and no "finished" line: check the .err files.
* Fixed-lag runs (jobs 50615163 ctr, 50615164 Ring14): 21 and 24 confident RFMS glycans in 20 and
  21 FLD peaks. TV(all assigned) 0.130 and 0.126; TV(protonated) - TV(all assigned) = -0.001
  (-0.002 to +0.000) and -0.007 (-0.027 to +0.016); shuffle p 0.83 and 0.46.
  Cleaning gives no gain here. Weakens any general claim that cleaning moves MS toward FLD.
* Pattern across the six FLD runs (share of intensity absorbed into relations -> TV gain):
  fetuin 2-AB 51.2% -> +0.037; IFN-b 2-AB 35.0% -> +0.078; IFN-b ProA 29.5% -> +0.066 and
  33.3% -> +0.056; IgG RFMS 5.1% -> -0.007 and 0.7% -> -0.001. Working hypothesis: the gain scales
  with how much signal sits in adducts/fragments; RFMS IgG has little. n = 6, not tested yet.
* Residual MS/FLD bias is per sialic acid: slope log10(MS/FLD) -0.288 and -0.265 per NeuAc,
  i.e. about half the MS response per sialic acid. Cleaning does not touch this.
* Unassigned ions at +45.061 Da (neutral) beside each major IgG glycan, nearly as intense as
  the parent (910.3971 2+ at 8.1e7 vs G0F 9.4e7). Matches C2H7N (45.0578), e.g. a
  dimethyl- or ethylammonium adduct; not in the adduct list. A +45.053-45.055 series also
  appears in the ProA runs; mass differs by about 7 mDa, so possibly a different species.
* m/z 708.513 (1+) is a background ion across the whole gradient in GPST000705 and in PXD077477.
* NH3-RA vs RFMS n=0 in both clean runs (see findings note).
* Jobs 50615134 / 50615135 crashed in fld_area: numpy has no attribute 'trapezoid'. The traceback
  shows numpy from /apps/eb/SciPy-bundle/2023.11 (numpy < 2.0), so a cluster module was loaded
  in the submitting shell and leaked into the job. Fix: validate.py and xic.py fall back to
  np.trapz; census.sbatch now prints the python and numpy it uses.
* Rerun with the fix, auto lag (job 50615625, Ring14): venv numpy 2.4.6; lag +0.236 min;
  TV(protonated) - TV(all assigned) = -0.007 (-0.027 to +0.016); NH3-RA n=0. Same as the fixed-lag run.
* Control auto-lag rerun (job 50615624): lag +0.261 min; TV difference -0.001 (-0.002 to +0.000).
  Same as fixed lag. GPST000705 runs closed.

## 2026-12-02: optional C2H8N+ carrier

* chemistry: C2H8N+ carrier (dimethyl- or ethylammonium; same formula); exchange vs H+ is
  C2H7N = 45.0578 Da. layers.exchange_combos takes a carrier list (default Na, K, NH4,
  unchanged; equivalence test passes). group_species and census_run take --carriers;
  census output prints the carriers used. 116 tests pass.
* Off by default: the +45.06 Da ions were seen first in GPST000705, so turning it on everywhere
  needs the decoy calibration to show it beats chance in the other runs too.
* census.sbatch now echoes its full argument list into the .out file, so each run records
  its own options (the options of the Nov 23 runs were not recorded in the logs).
* GPST000705 with --carriers Na,K,NH4,C2H8N (jobs 50748848 ctr, 50748849 Ring14, fixed lag):
  adduct family target/decoy/chance 263 / 48.8 / 18.5% -> cutoff 0.020 (0.2 ppm) and
  170 / 23.8 / 14.0% -> 0.036 (0.4 ppm); without the carrier 163 / 33.8 / 20.7% -> 0.000 and
  106 / 16.5 / 15.6% -> 0.152. TV(protonated) - TV(all assigned) = -0.035 (-0.107 to +0.063)
  and -0.040 (-0.130 to +0.033), from -0.001 and -0.007. No gain; intervals include zero.
  The pooled adduct family has a high chance share in these runs, so its cutoff is very tight.
* Same runs: absorbed intensity 6.9% (ctr, was 0.7%) and 6.6% (Ring14, was 5.1%).
  TV(all assigned) 0.183 and 0.158 (was 0.130 and 0.126); TV(protonated) 0.148 and 0.118.
  Absorbing the +C2H7N ions moves MS away from FLD. So more absorbed signal does not by itself
  mean a better match; the hypothesis must be about correct relations, not absorbed share.
  Decision: C2H8N stays off by default.

## 2026-12-03: rebuilding the four Nov 23 FLD runs

* Original command lines were not kept (bash history empty). scripts/slurm/fld_set.sh submits
  all four with settings rebuilt from this log: fetuin 2-AB window 15-50, default noise and
  max-shift; PXD077477 runs window 22-78 (5,429 MS1 scans 22-78 min), noise 500,
  max-shift 15, FLD from UV1 Emission_1; lag auto everywhere. First run "base" checks that
  these settings reproduce the Nov 23 numbers; "c2h8n" adds the C2H8N+ carrier.
* Base pass (jobs 50750562-65, commit d787423) reproduces the Nov 23 results exactly:
  fetuin +0.037 (+0.002, +0.085), 51.2% absorbed; IFN-b 2-AB +0.078 (-0.108, +0.190), 35.0%;
  ProA a +0.066 (+0.027, +0.111), 29.5%; ProA b +0.056 (+0.025, +0.101), 33.3%. Rebuilt
  settings confirmed; all four now have recorded command lines.
* C2H8N pass (jobs 50750566-69): extra adduct targets vs extra decoys over base:
  fetuin +20 vs +24.5 (chance 3.1% -> 9.4%, cutoff 10.0 -> 6.5 ppm, absorbed 51.2% -> 45.7%,
  TV gain +0.037 -> +0.025 (-0.006, +0.072)); IFN-b 2-AB +1 vs +0.3; ProA a +5 vs +4.6;
  ProA b +11 vs +2.3. GPST000705 for comparison: ctr +100 vs +15.0, Ring14 +64 vs +7.3.
  The +C2H7N relation beats chance clearly only in GPST000705 (lab- or run-specific ion);
  elsewhere it adds about as many chance matches as real ones and dilutes the adduct cutoff.
  C2H8N stays off by default; available as an option.

## 2026-12-03 (2): FLD validation figure, six runs

* data/results/fld_validation/: four tables replaced by the base-pass outputs (same numbers,
  now with raw intensities) and two IgG RFMS tables added (fixed-lag runs 50615163, 50615164).
* fig_fld_validation.py: six scatter panels (A-F) and panel G with bootstrap intervals and
  shuffle p recomputed from the tables: fetuin <0.001, IFN-b 2-AB 0.184, ProA a 0.003,
  ProA b 0.018, IgG ctr 0.867, IgG Ring14 0.462. Two differ slightly from the logs
  (0.187, 0.831) because the tables store intensities to 6 significant figures.

## 2026-12-03 (3): go/no-go update

* docs/phase1/go_no_go.md: Dec 3 section. Six-run table, narrower claim, C2H8N decoy test,
  RFMS prediction held, open items. Recommendation GO with the narrower claim.

## 2026-12-03 (4): exchangeability without systematic families

* fdr.systematic_families: band matches (15-30 ppm) linked when one residue apart (Hex, HexNAc,
  dHex, NeuAc, NeuGc; within 5 ppm of mass) with signed errors within 2 ppm; groups of >= 3
  removed. Applied to target and every decoy library in the same way (decoys restricted to the
  same query set), so the check stays symmetric. exchangeability_without_families reports the
  filtered ratio and how many band matches each side lost. census_run prints it under the
  existing line. Test: null simulation ratio stays in 0.8-1.25; a planted six-member NeuAc
  series at +20 ppm is removed as one family. On the printed ProA b band list it marks the
  2955.15 / 3101.22 / 3392.32 / 3683.41 series (7 entries) and leaves the pair 2338.93 / 2630.02.
  117 tests pass.
* fld_set.sh now also submits the two IgG RFMS runs (fixed lags) and PXD078897 MS113.

## 2026-12-03 (5): exchangeability with families removed (jobs 50763821-26)

| Run | Raw: target / decoy mean / ratio | Families removed: target / decoy | Filtered: target / decoy / ratio |
|---|---|---|---|
| Fetuin 2-AB | 17 / 12.0 / 1.42 | 0 / 0.0 | 17 / 12.0 / 1.42 |
| IFN-b 2-AB | 1 / 3.2 / 0.31 | 0 / 0.0 | 1 / 3.2 / 0.31 |
| IFN-b ProA a | 24 / 7.7 / 3.13 | 10 / 1.6 | 14 / 5.9 / 2.37 |
| IFN-b ProA b | 23 / 7.8 / 2.95 | 11 / 0.6 | 12 / 7.1 / 1.69 |
| IgG RFMS ctr | 22 / 14.4 / 1.53 | 6 / 3.2 | 16 / 10.9 / 1.46 |
| IgG RFMS Ring14 | 18 / 8.8 / 2.04 | 3 / 2.5 | 15 / 6.2 / 2.44 |

* Pooled over the six runs: raw 105 / 53.9 = 1.95 (Poisson 95% CI on the target count,
  decoy mean held fixed: 1.59-2.36); filtered 75 / 45.3 = 1.66 (1.30-2.08).
* The family filter explains part of the ProA excess, not all of it. After removal, targets
  still exceed decoys about 1.7-fold in the 15-30 ppm band, i.e. decoys under-sample chance
  target matches by about 40% (1 - 1/1.66). Composition q-values are optimistic by about that
  factor where non-glycan or unlisted ions are present. Weakens condition 3; flagged.
* Per-run counts are small (1-17 targets); only the pooled interval excludes 1.
* PXD078897 (job 50763827) had not finished when grepped.
* Hypothesis for the excess: an odd-H shift moves each decoy off the mass-defect line that real
  CHNO molecules follow (3 H = 3.0235 Da: nominal +3 with +0.0235 Da defect, while glycan-like
  molecules gain about 0.001 Da of defect over 3 Da). Unrelated real ions in the band then sit
  nearer targets than decoys. Prediction: band matches fall as |shift| grows (+/-3H defect
  offset 0.0235 Da, +/-9H 0.0705 Da). census_run now prints decoy band matches per library.

## 2026-12-04: decoy band matches by odd-H library (jobs 50770484-90, all seven runs)

* Pooled scaled decoy band matches (15-30 ppm): +3H 78.4, +5H 59.4, +7H 71.9, +9H 46.5,
  -3H 82.1, -5H 87.1, -7H 72.0, -9H 37.4. By shift size: |3H| 160.5, |5H| 146.5, |7H| 143.9,
  |9H| 83.9. Spearman rho over the eight libraries -0.78 (p 0.022; libraries share queries,
  so p is approximate).
* Pooled target band matches over the same seven runs: 130 (PXD078897's 25 from job 50561880,
  same settings). Target / per-library decoy mean: 1.62 against |3H|, 3.10 against |9H|,
  1.94 against all eight. A straight-line fit of decoy count on defect offset (0.0235-0.0704 Da)
  extrapolates to 101.7 per library at zero offset, ratio 1.28.
* Reading: the defect offset explains part of the excess (mostly the 9H libraries), not all.
  Even the closest odd-H decoys under-sample chance target matches by about 38% (1 - 1/1.62).
* Options: (a) band-calibrated q-values, scaling decoy counts per run by the family-filtered
  band ratio (floor 1); (b) a decoy design that stays on the CHNO mass-defect line.

## 2026-12-04 (2): defect-preserving ("lattice") decoys

* fdr.lattice_decoy_libraries: decoy = t + k * t / N for k = +/-3,5,7,9, where N is the
  target's nominal mass (census.target_nominal: sum of rounded residue, water and end-group
  masses). Each decoy keeps its target's defect per dalton, so it stays on the line real CHNO
  molecules follow. Decoys within 10 ppm of a target are removed and counts scaled, as before.
* Simulation (2,500 targets with defect 0.00035/Da; 20,000 unrelated ions on the same line,
  defect sd 2e-5 to 2e-4 per Da): odd-H ratio 2.82, 1.81, 1.58, 1.55; lattice 1.02, 1.01, 1.09,
  1.03. The odd-H excess seen in real data (1.6-1.9) appears in simulation from the defect
  offset alone. Unit test added (odd-H > 1.4; lattice 0.85-1.2). 119 tests pass.
* census_run --decoys {oddH, lattice}; default stays oddH until the real-data test.

## 2026-12-04 (3): lattice decoys on real data (jobs 50792618-24): hypothesis not supported

| Run | Raw ratio odd-H -> lattice | Family-filtered lattice | q <= 0.05 species odd-H -> lattice |
|---|---|---|---|
| Fetuin 2-AB | 1.42 -> 1.44 | 17 / 11.8 = 1.44 | 56 -> 39 |
| IFN-b 2-AB | 0.31 -> 0.48 | 1 / 2.1 = 0.48 | 34 -> 14 |
| IFN-b ProA a | 3.13 -> 3.66 | 14 / 6.2 = 2.27 | 69 -> 67 |
| IFN-b ProA b | 2.95 -> 3.02 | 12 / 6.2 = 1.94 | 91 -> 91 |
| IgG RFMS ctr | 1.53 -> 1.17 | 16 / 12.3 = 1.30 | 31 -> 31 |
| IgG RFMS Ring14 | 2.04 -> 1.31 | 15 / 8.0 = 1.87 | 31 -> 35 |
| PXD078897 | 1.93 -> 2.14 | 19 / 11.7 = 1.63 | 86 -> 83 |

* Pooled, family-filtered, six FLD runs: lattice 75 / 46.6 = 1.61 (1.27-2.02) vs odd-H
  75 / 45.3 = 1.66. All seven: lattice raw 130 / 72.3 = 1.80, filtered 94 / 58.3 = 1.61.
* The defect offset is not the cause in real data: decoys that keep the target's defect per
  dalton leave the excess where it was. The simulation (2026-12-04 (2)) shows the mechanism can
  produce such an excess; the real data show it does not account for this one.
* Lattice decoys cut confident species in the 2-AB runs (fetuin 56 -> 39, IFN-b 2-AB 34 -> 14)
  and leave FLD conclusions unchanged where checked (fetuin +0.057 (+0.003, +0.098) on 17
  glycans; ProA a +0.067; ProA b +0.056; IgG -0.001, -0.007). Default stays odd-H.
* Next hypothesis: the 15-30 ppm band is not free of true matches (heavy tail of mass errors:
  weak or overlapping ions). Test: scripts/band_profile.py counts species per 5-ppm error bin
  out to 50 ppm; chance gives a flat profile, a true-match tail raises 15-30 above 30-50.

## 2026-12-04 (4): species per error bin (scripts/band_profile.py, seven lattice-run tables)

* Pooled species per |ppm| bin: 0-5 454, 5-10 66, 10-15 50, 15-20 54, 20-25 37, 25-30 39,
  30-35 19, 35-40 13, 40-45 13, 45-50 23. Chance level from 30-50 ppm: 68 / 4 = 17 per bin.
  The 15-30 band holds 130 (43 per bin), about 2.5 times chance.
* Band species are not weak: median intensity in 15-20 ppm is 1e5 (ProA a) and 2e5 (ProA b)
  against 2e5 at 0-5 ppm. So this is not a tail of poorly measured true matches.
* IgG runs show spikes (10-15: 19 and 9; 25-30: 15 and 14; 45-50: 11 and 10) rather than a
  smooth fall: discrete offsets, as from real species with an unlisted small mass difference.
* Reading: the 15-30 band contains real near-miss species (unlisted chemistry), so it cannot
  test decoys. The excess there does not show that decoys under-sample chance matches.
  census_run now also prints exchangeability in 30-50 ppm, where the profile is at chance level.

## 2026-12-04 (5): exchangeability in 30-50 ppm (jobs 50793331-37, odd-H)

| Run | 15-30 ppm | 30-50 ppm: target / decoy mean / ratio |
|---|---|---|
| Fetuin 2-AB | 1.42 | 8 / 9.1 / 0.88 |
| IFN-b 2-AB | 0.31 | 0 / 1.0 / 0.00 |
| IFN-b ProA a | 3.13 | 4 / 3.6 / 1.12 |
| IFN-b ProA b | 2.95 | 4 / 4.2 / 0.94 |
| IgG RFMS ctr | 1.53 | 24 / 14.9 / 1.61 |
| IgG RFMS Ring14 | 2.04 | 16 / 7.9 / 2.02 |
| PXD078897 RFMS | 1.93 | 12 / 6.3 / 1.89 |

* 2-AB and ProA pooled (labs 1 and 2): 16 / 17.9 = 0.89 (95% CI 0.51-1.45). Decoys match chance
  where the band is free of real species; the 15-30 excess there was real near-miss species.
* RFMS pooled (labs 3 and 4): 52 / 29.1 = 1.79 (1.33-2.34). The excess persists to 50 ppm in
  all three RFMS runs, from two labs. Label-specific; IgG profiles show spikes at fixed ppm,
  so real species may reach this band too. Composition q-values in RFMS runs: exchangeability
  not shown.
* scripts/near_miss.py lists 10-50 ppm species with their offset in mDa, to find shared offsets.

## 2026-12-04 (6): RFMS near-misses are ungrouped adduct ions; adduct family split

* near_miss.py on the band3050 tables. In both IgG runs the strongest 10-50 ppm species
  co-elute with the major glycans (G0F 16.43-16.46 min, G1F 19.52-20.03, G2F 22.61-22.64).
  Mass differences to the co-eluting glycan:
  +37.952 Da (K - H, calc. 37.956; -1.8 to -2.4 ppm): ctr 1811.6738, 1973.7282; Ring14
  1811.6734, 1973.7252, 1973.7258, 2135.7786. +21.982 (Na - H): ctr 1998.7846.
  +83.953 Da (five species, both runs; 3 Na - 3 H + H2O fits within 2 ppm, not identified),
  +52.912, +143.033 and +135.92 Da (not identified).
* So in RFMS IgG, real K and Na adduct ions were left as separate species and landed 10-12 ppm
  from unrelated targets. Cause: the pooled adduct family. Its chance share was 15-21% in these
  runs (many Na/K/NH4 mixtures), giving cutoffs of 0.000 (ctr) and 0.152 (1.5 ppm, Ring14), so
  K adducts at about -2 ppm were not absorbed.
* ProA a near-misses cluster at +60 mDa (9 of 34; the 2955-3683 Da family, different RTs).
  PXD078897 near-misses cluster at -55 to -50 mDa and +52 to +55 mDa (not identified).
* Change: relation_family splits adducts into "adduct" (one cation for one proton, no isotope
  error) and "adduct_multi" (mixtures, isotope errors), each with its own decoy-calibrated
  cutoff. Equivalence test updated (same groups when both get the old settings). 119 pass.

## 2026-12-04 (7): adduct split on the seven runs (jobs 50793823-31)

| Run | adduct: target / decoy -> cutoff | adduct_multi | absorbed | 30-50 ratio | q <= 0.05 (before) | TV diff |
|---|---|---|---|---|---|---|
| Fetuin 2-AB | 74 / 0.8 -> 8.7 ppm | 285 / 9.8 -> 10.0 | 51.2% | 0.88 | 56 (56) | +0.037 |
| IFN-b 2-AB | 26 / 0.0 -> 6.6 | 32 / 1.5 -> 9.5 | 35.0% | 0.00 | 34 (34) | +0.078 |
| ProA a | 67 / 0.0 -> 8.3 | 112 / 2.2 -> 9.7 | 29.5% | 1.12 | 69 (69) | +0.066 |
| ProA b | 104 / 0.0 -> 9.9 | 146 / 1.2 -> 9.9 | 33.3% | 0.94 | 91 (91) | +0.056 |
| IgG ctr | 35 / 0.0 -> 4.4 | 128 / 33.2 -> 0.0 | 3.6% (0.7%) | 2.12 (1.61) | 7 (31) | -0.004 |
| IgG Ring14 | 27 / 0.0 -> 2.5 | 79 / 16.5 -> 0.3 | 5.7% (5.1%) | 1.96 (2.02) | 29 (31) | +0.001 |
| PXD078897 | 197 / 0.2 -> 9.9 | 410 / 20.5 -> 9.5 | 43.8% (43.9%) | 1.89 (1.89) | 90 (86) | n/a |

* Single-cation adducts have near-zero chance (0.0-1.0%) everywhere; the chance share sits in
  adduct_multi (up to 26%). The 2-AB and ProA results are unchanged.
* RFMS: the split does not bring the 30-50 ratio to 1 (2.12, 1.96, 1.89). The remaining near-
  misses are the unidentified offsets (+83.953, +52.912, +143.033, +135.92 Da in IgG).
* IgG ctr confident species fell from 31 to 7 with only 33 more absorptions. Not explained yet;
  check the recalibration (anchor count) before keeping the split.
* Cause of the IgG ctr drop (31 -> 7): recalibration. With the split, 6 anchor species
  remained (8 before; why two dropped out is not checked) and gave offset +2.34 ppm at 2 kDa,
  slope +2.60 ppm/kDa (before: +1.69 ppm, slope +0.01). The 2973.2 Da band species moved from +27.0 to +23.8 ppm.
  A slope from anchors over a narrow mass range shifts every species outside it.
* Fix: recalibrate fits a slope only when anchors span >= 1 kDa, else removes the median offset.
  census_run prints the anchor span. Test added; 120 pass. All seven runs need a rerun.

## 2026-12-04 (8): recal rerun (jobs 50794076-82)

* The span rule did not touch IgG ctr: its 6 anchors span 1.11 kDa, so the slope (+2.60 ppm/kDa)
  was still fitted and confident species stayed at 7. My diagnosis (narrow span) was wrong for
  this run; the anchor masses had not been checked.
* Runs where the rule removed a slope: IFN-b 2-AB (span 0.46 kDa; slope -0.38 -> 0; q <= 0.05
  34 -> 35; TV diff +0.078 -> +0.082) and ProA b (0.74 kDa; -0.81 -> 0; 91 -> 91; 15-30 ratio
  2.95 -> 2.60, 30-50 0.94 -> 1.04; TV diff +0.056 unchanged). Others unchanged.
* census_run now lists the anchors (mass, RT, charges, error before and after), to see which
  anchors set the IgG ctr slope.

## 2026-12-04 (9): anchor check (jobs 50794710 split, 50794711 merged, IgG RFMS ctr)

* Observed: merged run has 8 anchors, split run 6. The two missing are 2135.7815 (22.606 min,
  raw -8.00 ppm) and 2426.8768 (26.577 min, -7.11 ppm). They co-elute with G2F 2097.8304
  (22.606) and G2FS1 2388.9275 (26.574) and sit +37.9511 and +37.9493 Da above them (K - H
  37.9559). They are K adduct ions that matched other compositions within 10 ppm; the split
  absorbs them into their parents, which is correct.
* The six remaining anchors (raw +1.17, +2.20, +2.40, +2.25, +4.01, +1.19 ppm) gave a Theil-Sen
  slope of +2.61 ppm/kDa. Leave-one-out on those six: offset-only mean |residual| 0.71 ppm,
  linear 1.28 ppm (worst -4.21 ppm at 2883.10 Da). The slope is not supported by the anchors.
* Fix: recalibrate adds a slope only if anchors span >= 1 kDa and the linear model has the lower
  mean absolute leave-one-out residual; otherwise median offset. Test uses these six anchors
  (slope must be 0). The 40-anchor drift test still recovers its slope. 121 pass.
* Not yet observed: whether confident species in IgG ctr return to about 31 with this fix.

## 2026-12-04 (10): leave-one-out recalibration on the seven runs (jobs 50794897-903)

* Slope kept only in PXD078897 (32 anchors over 2.77 kDa, +1.04 ppm/kDa; 90 confident as before).
  Dropped elsewhere: fetuin -0.05 -> 0 (56 confident, unchanged), ProA a +0.03 -> 0 (69,
  unchanged), IgG ctr +2.60 -> 0 (offset +2.23 ppm). FLD TV differences unchanged in the 2-AB
  and ProA runs (+0.037, +0.082, +0.066, +0.056); IgG ctr -0.005 (-0.020, +0.003), Ring14 +0.001.
* IgG ctr confident species: 16 (7 with the slope; 31 in the merged-adduct run). Not explained.
  Open question: whether some of the 31 were adduct ions matched to wrong compositions (as the
  two false anchors were). scripts/compare_confident.py lists confident species of one run and
  what another run made of the same features.
* compare_confident.py, merged run (31) vs leave-one-out run (16), IgG ctr. 15 merged-only species:
  - 4 were adduct ions now absorbed into their parents: 2176.8086 and 2014.7568 (1K),
    2248.8516 and 2701.9986 (1Na). In the merged run they carried isobar flags; correct removals.
  - 2 now classed adduct/isotope (1830.7434 q 0.055, 2198.7738 q 0.085).
  - 9 are labelled glycans still read as protonated species, with errors about 0.54 ppm more
    negative (e.g. G0F 1773.7210: -0.51 -> -1.05 ppm) and q rising from 0.017-0.039 to
    0.066-0.094. Their q crossed 0.05 because the recalibration offset changed from +1.69 to
    +2.23 ppm (median of the six genuine anchors).
* Reading: the merged-run count of 31 included 4 adduct ions; the remaining loss is the q-value's
  sensitivity to a half-ppm offset in a run with few confident species. Not yet checked: where
  the bulk of confident labelled glycans sits after correction (if near -1 ppm, the six-anchor
  median overcorrects).
* Check (20 strongest labelled glycans, IgG ctr, leave-one-out run): median error -0.16 ppm,
  range -2.02 to +1.78 ppm. The six-anchor offset does not overcorrect; the second-pass idea is
  not needed. In this run true glycan errors spread about +/-2 ppm, and q passes 0.05 near
  0.8 ppm (G0F at -1.05 ppm has q 0.066). The lower confident count is the cost of FDR control
  at this run's mass precision, plus the 4 adduct ions removed. Split and leave-one-out stay.

## 2026-12-04 (11): figure and go/no-go on code 6eb2416

* data/results/fld_validation/ replaced by the fld_set_loo tables. The figure now computes
  shares from raw areas (6 significant figures); TV differences match the census logs.
  IFN-b 2-AB gains one peak (9; Hex8HexNAc5NeuGc1). IgG ctr has 12 peaks (G0F not confident).
* go_no_go.md: Dec 4 section (method changes, six-run FLD table, 30-50 ppm exchangeability).

## 2026-12-04 (12): RFMS near-miss ions, MS2 and next test

* ms2_precursor_ions.py on IgG ctr: 6669 MS2 spectra. Controls G0F (1773.7211; 23 spectra,
  16.28-16.89 min) and G1F (1935.7765; 40 spectra) show HexNAc oxonium 204.0867, 366.1395, the
  RFMS Y1 533.2718 and Y1+Fuc 679.3297 (calc. from GlcNAc 221.0899 + RFMS 311.1746 + H+).
  None of the near-miss ions (1857.6740, 2019.7292, 1826.6324, 2078.8108, 1909.6444) nor the
  K adduct control 1811.6738 was selected for MS2. MS2 cannot decide.
* Formula search (C, H, N, O, Na, K, Cl, S, P; within 3 mDa) gives no convincing small formula
  for +83.953, +52.912, +143.033 or +135.92 Da.
* scripts/coelution.py: MS1 traces of parent and candidate; Pearson r within +/- 0.3 min of the
  parent apex, apex shift, intensity ratio, and M+1/M+2 isotope ratios. Synthetic test: an
  adduct with the parent's profile gives r 1.00, dRT 0; an ion with another profile r 0.18.
* coelution.py on IgG ctr (about 26 MS1 scans per min, so apex resolution about 0.04 min):
  every candidate tracks its parent: r 0.97-1.00, apex shift 0.000 min, at 0.3-3.0% of the
  parent signal. The same offsets recur on three parents: +83.95 (G0F, G1F, G2F), +52.91 (all
  three), +143.03 (all three); +135.92 on G0F. K control (+37.953): A2 0.44 -> 0.52, as for one
  K. Unknown offsets: A2 shifts -0.08 to +0.06 against the parent, so no Cl (+0.32); K not shown.
* Reading: the near-miss ions are formed from the glycans in the source (same profile, fixed
  offsets across glycans), not unrelated background. Their chemistry is still unknown.

## 2026-12-04 (13): offset discovery with time-shift decoys (--learn-offsets)

* Literature check (quick search): data-driven adduct discovery from m/z differences among
  covarying ions exists in metabolomics (e.g. mzAdan, Anal Bioanal Chem,
  doi:10.1007/s00216-020-03019-3, found Ca adducts; mass-difference networks). Not found in
  that search: an FDR for discovered offsets, or their effect on composition-FDR decoys, or
  either in released-glycan LC-MS. Needs a fuller search before any novelty claim.
* glyverity.discover.discover_offsets: mass differences between co-eluting species (apex within
  0.08 min; stronger species is the parent), excluding known relations and one- or two-residue
  differences (census.known_offsets); windows of <= 0.01 Da; count distinct parents per offset.
  Decoys pair each species with species +/-1, 2, 3 min away (same masses, no co-elution). The
  parent-count threshold is the smallest k >= 3 where decoy offsets with >= k parents over
  target offsets with >= k parents is <= 5%.
* Simulation: 30 null runs (300-1,500 species), 0 false offsets; an offset planted on 3 parents
  found in 18 of 20 runs, on 4-6 parents in all. Unit tests added.
* group_species(extra_relations=...) adds learned offsets as family "learned", decoy-calibrated
  like the others. census_run --learn-offsets: discover after the first grouping, regroup.
  125 tests pass. Off by default until tested on the seven runs.

## 2026-12-04 (14): first real-data run of offset discovery (jobs 50796056-62)

* Glycan-related offsets found: +45.0579 Da (C2H7N, calc. 45.0578) on 20 IgG ctr parents and
  14 Ring14 parents (G0F, G1F, G2F, G2FS1, ...); +83.9516 on 4 Ring14 glycans; in ProA a/b
  +45.0547 and +45.0544 (4 and 5 parents; 3 mDa from C2H7N, so possibly another species).
* Problems:
  - Polymer ladders: +44.0263 Da (C2H4O, calc. 44.0262) on 78 IgG ctr parents with multiples
    (+88.05, +132.08, +176.11, +220.13, +264.16) and cross-offsets between ladder ions
    (703.51, 747.54, 791.56 ... z=1, present at many retention times). Real relations, but among
    background ions, not glycan ion forms. IFN-b 2-AB also gave +44.0259 (4 parents, 70.7 min).
  - Known relations in reverse sign: -21.9807 (Na; IFN-b 2-AB), -45.0580 (Ring14), because
    known_offsets held one sign only.
  - Artefact: -0.5011 Da on 8 PXD078897 parents (half a 13C step; charge or isotope pick).
  - Ring14: 104 offsets accepted at k >= 3 (target 104, decoy 1.0); species 310 -> 82, confident
    29 -> 13, 30-50 ratio 3.47. IgG ctr: threshold k >= 16, 14 offsets, species 479 -> 299,
    confident 16 -> 33, 30-50 ratio 1.51, TV diff -0.025 (-0.060, +0.011).
  - 2-AB and ProA FLD results essentially unchanged (+0.037; +0.064; +0.065; +0.054).
* Not usable as run. Fixes: parents must match a glycan composition within 10 ppm (target and
  decoys alike); known offsets in both signs; offsets below 2.5 Da excluded. Test added: a
  44.0262 Da ladder among non-glycan ions is found without the parent limit and not with it.
  126 tests pass.

## 2026-12-04 (15): offset discovery with glycan-matched parents (jobs 50809562-68)

* No offset learned in fetuin 2-AB, IFN-b 2-AB or PXD078897; their results are unchanged.
* ProA a/b: +45.0547 (4 parents) and +45.0544 (5); 4 and 6 absorptions; FLD unchanged
  (+0.065, +0.054); 30-50 ratio 1.26 and 1.12.
* IgG RFMS, offsets learned in both runs independently (ctr parents / Ring14 parents):
  +45.0579 / +45.0577 (18 / 11), +73.0900 / +73.0891 (4 / 7), +236.0464 / +236.0458 (7 / 7),
  +83.9528 / +83.9516 (4 / 4), +153.1115 / +153.1109 (5 / 4), +344.1007 / +344.0996 (3 / 4).
  Ctr only: +52.9123 (5), +190.0391 (4). Parents are the main IgG glycans.
* Formula search (CHNO + Na, K, S, P; within 1.5 mDa): +45.0579 = C2H7N (0.05 mDa);
  +73.0895 = C4H11N (0.35 mDa; the only CHNO formula). RapiFluor-MS carries a
  2-(diethylamino)ethyl group (CAS 1429047-69-7), so C4H11N fits diethylamine from the tag.
  Mass-based only, not identified. Other offsets have no convincing formula.
* Effect of absorbing them: absorbed intensity 3.6% -> 23.2% (ctr), 5.7% -> 23.9% (Ring14).
  TV diff -0.005 -> -0.027 (-0.065, +0.013) and +0.001 -> -0.040 (-0.088, +0.001): MS moves
  away from FLD. 30-50 ratio 2.04 -> 1.62 and 1.98 -> 2.34; pooled RFMS 41 / 21.5 = 1.91 vs
  53 / 26.7 = 1.99 before. Absorption does not fix RFMS exchangeability.
* Reading: discovery finds real, reproducible glycan ion forms and nothing in clean runs. Summing
  them into their parents makes quantity worse, as with C2H8N before, so their formation is not
  proportional to glycan amount. Proposed: learned offsets reported (annotation and share of
  signal), not absorbed, by default.

## 2026-12-04 (16): offsets reported, not counted in quantity (--offsets, default report)

* census_run --offsets {report, absorb, off}; default report. Discovery runs on every census;
  learned ions are grouped with their glycan (decoy-calibrated "learned" family, feature class
  "learned ion form") but Species.quant_intensity leaves them out, so the FLD comparison and
  quantities use the glycan's other ions only. 'absorb' restores counting; 'off' skips.
* Test: a glycan with a K adduct and a learned +83.953 ion: one species, intensity 9.3e7,
  quantity 9.2e7. 127 tests pass.

## 2026-12-04 (17): report mode on the seven runs (jobs 50809844-50, default settings)

| Run | learned offsets | confident (q <= 0.05) | FLD glycans / peaks | TV(prot) - TV(all) | 30-50 ratio |
|---|---|---|---|---|---|
| Fetuin 2-AB | none | 56 | 22 / 13 | +0.037 (+0.002, +0.085) | 0.88 |
| IFN-b 2-AB | none | 35 | 9 / 9 | +0.082 (-0.096, +0.204) | 0.00 |
| ProA a | +45.0547 (4) | 69 | 53 / 38 | +0.066 (+0.027, +0.111) | 1.26 |
| ProA b | +45.0544 (5) | 91 | 53 / 35 | +0.056 (+0.025, +0.101) | 1.12 |
| IgG RFMS ctr | 8 offsets | 33 (16 with offsets off) | 26 / 23 (12 peaks off) | -0.001 (-0.014, +0.023) | 1.62 |
| IgG RFMS Ring14 | 6 offsets | 33 (29 off) | 24 / 21 | +0.001 (-0.017, +0.017) | 2.34 |
| PXD078897 | none | 90 | n/a | n/a | 1.89 |

* Report mode leaves the 2-AB, ProA and PXD078897 results unchanged, recovers confident species
  in IgG (16 -> 33 ctr, 29 -> 33 Ring14; ctr FLD peaks 12 -> 23), and keeps the IgG TV
  differences near zero (absorb mode gave -0.027 and -0.040).
* RFMS exchangeability still above 1 (1.62, 2.34, 1.89): open.
* Figure fig_fld_validation rebuilt from the report-mode tables (only igg_rfms_ctr.tsv changed:
  12 -> 23 peaks). Panel G values match the census logs above. Panel G labels now use true minus
  signs.

## 2026-12-04 (18): novelty search, offset discovery and RFMS amine ions

* Closest precedent found: GlobalStd (Yu, Olkowicz, Pawliszyn, Anal. Chim. Acta 2019) discovers
  frequent mass differences within RT clusters with a frequency cutoff, no decoy. Our offset
  discovery is not new as such; the time-shift null with a per-offset error rate is the claim.
* No report found of +C2H7N or +C4H11N ions of RFMS or ProA glycans. Hypothesis and test written
  in docs/phase1/prior_art.md.
* GlobalStd paper read in full (accepted manuscript). It already reports PMD 45.06 (C2H7N) as an
  unknown adduct in unlabeled fish extracts, so +C2H7N is dropped as an RFMS finding. Earlier
  line in prior_art.md linking it to ProA corrected: ProA offsets are 3 mDa off C2H7N (see
  2026-12-04 (15)). +C4H11N remains unreported, one lab only.
* GPST000705 paper read: mobile phase A 200 mM ammonium formate pH 4.4, B acetonitrile; no amine
  additive. Stated solvents do not explain +C4H11N or +C2H7N. Catalog row updated.

## 2026-12-04 (19): MS2 of the amine ions (job 50811302; data/results/ms2_amine/)

* +C4H11N (+73.089): no MS2 spectrum selected any of the four adduct precursors in either run.
  Untested; stays a hypothesis.
* +C2H7N (+45.058), four IgG glycans (FA2, FA2G1, FA2G2, FA2G2S1), both runs, 8-40 min only
  (three 3+ matches at 2.6-2.8 min, in the void, dropped). In MS2 of the adduct ion
  ([M+2H+C2H7N]2+), the protonated glycan [M+2H]2+ appears as a product (fragment within 20 ppm):
  ctr 15/21, 24/27, 12/12, 5/5 spectra; Ring14 19/25, 25/30, 19/21, 7/7 (126 of 148).
  Median intensity relative to base peak, adduct vs the parent's own MS2 (where [M+2H]2+ is the
  unfragmented precursor): ctr 0.019 vs 0.000, 0.065 vs 0.012, 0.097 vs 0.049, 0.887 vs 0.745;
  Ring14 0.018 vs 0.000, 0.061 vs 0.012, 0.155 vs 0.046, 0.864 vs 0.549. Adduct and parent MS2
  share HexNAc/HexHexNAc oxonium ions and RT ranges.
* Reading: the +45 ions lose exactly C2H7N and return to the protonated glycan, as a loosely
  bound amine adduct would. Dimethylamine and ethylamine cannot be told apart here. Protonated
  amine ions (46.065, 74.096) were not seen in any spectrum (may be below the MS2 scan range;
  not checked). Assumes the isolation window excludes [M+2H]2+, 22.5 m/z below the adduct
  precursor; isolation width not read from the mzML.
* Consequence: supports reporting +C2H7N ions with their glycan (report mode), not as species.

## 2026-12-04 (20): what fills the 30-50 ppm band (job 50811642; data/results/band3050_report/)

* scripts/band_species.py: species at 30-50 ppm with the strongest confident species (q <= 0.05)
  eluting within 0.1 min and the mass difference to it.
* Counts (co-eluting / in band): fetuin 6/8, IFN-b 2-AB 0/0, ProA a 0/4, ProA b 3/4, IgG ctr
  14/15, IgG Ring14 14/14, PXD078897 9/12. Co-elution alone does not separate the runs (fetuin
  6/8); recurring differences do.
* Recurring differences (0.01 Da bins, >1): none in fetuin, ProA a/b, PXD078897. IgG ctr:
  +126.09 x4. IgG Ring14: +126.09 x4, +45.06 x2, +102.08 x2, +135.92 x2. Also in both IgG runs:
  +427.03 (on G0F) and -312.10 (on FA2G2S1), each once per run; +103.08 (ctr) and +127.10
  (Ring14), 1.00 Da above +102.08 and +126.09 (13C read as monoisotopic, not checked).
* +126.09 partners: ctr G2F, G1F (20.03 min), 1976.80, 2138.86; Ring14 G2F, G1F (19.52 and
  20.02 min, two isomers), 1976.80. It was not among the learned offsets. Formula search (C, H, N, O, Na, K, S, P; within 1.5 mDa): no convincing formula for
  +126.0926, +102.0781 or +135.9226; +427.034 has 118 fits.
* The strongest band species in both IgG runs (2928.16, 1.4-2.0e6) is +45.058 above 2883.10, the
  learned C2H7N offset, yet stands as its own species. Not explained yet.
* Reading: in GPST000705 the band holds glycan ion forms with recurring offsets that discovery
  did not learn, so the 30-50 ppm excess there is real ions, not biased decoys. PXD078897 shows
  no recurrence; its band species are mostly multi-cation adduct species (not resolved here).
* Next: discovery now prints its 15 strongest candidate offsets with parent counts, to see why
  +126.09 (4 parents) was not learned at k = 4; scripts/slurm/offset_diag.sbatch reruns the two
  IgG runs with it.

## 2026-12-04 (21): why +126.09 was not learned (job 50811843; data/results/offset_diag/)

* Same results as the report runs (ctr 15 band species, ratio 1.62; Ring14 14, 2.34).
* The 15 strongest candidate offsets in discovery go down to single-parent offsets, and neither
  +126.09 nor +102.08 is among them (ctr; Ring14 likewise). So discovery saw no pair at these
  offsets at all, although the final species list has four +126.09 pairs per run.
* Not a known offset: no Na/K/NH4 mixture (0-6 each, 0-2 13C) within 10 ppm gives +126.09,
  +102.08 or +135.92.
* Hypothesis (untested): discovery runs on the first grouping, which applies every relation at
  full tolerance before decoy calibration. There these ions were absorbed into some species
  (e.g. as a reread or adduct_multi relation, whose calibrated cutoffs later fall to 0 and
  release them), so they were never separate species to pair. Test: --offset-diag reruns
  discovery on charge-state species only (all pass-2 cutoffs 0) and, for candidates found only
  there, prints how the first grouping had read the ion. Smoke-tested on synthetic data; test
  added for zero cutoffs (129 pass). Job: scripts/slurm/offset_diag.sbatch (output offset_diag2).

## 2026-12-04 (22): +126.09 hidden by a chance adduct-mixture reading (job 50812186)

* --offset-diag (discovery on charge-state species only) finds +126.09 on 6 parents (ctr) and 5
  (Ring14). In the first grouping, every one of these ions had been absorbed as '2Na+2NH4 M+3'
  of the glycan's +C2H7N ion (e.g. 1899.8134 into 1818.7797 = G0F + 45.058; ctr and Ring14
  alike). Arithmetic: 2 x 21.98194 + 2 x 17.02655 + 3 x 1.00335 = 81.0270 Da against an observed
  81.0337 (6.7 mDa, 3.5 ppm at 1900 Da), inside the 10 ppm first-pass tolerance. The
  adduct_multi family has a 17-24% chance share in these runs, and its calibrated cutoff (0.000
  and 0.034) later releases these ions, which is how they reach the 30-50 ppm band as separate
  species. Hypothesis of (21) confirmed.
* Charge-state-only discovery is not the fix: it also returns differences between two ion forms
  of one glycan (e.g. Ring14 +51.1085 and synthetic +51.1072 = +73.0891 - 21.9819, +88.1401 =
  +126.09 - 37.95 K), because nothing is grouped there.
* Change (option, default unchanged): --offset-rounds N. Round 1 as before; each later round runs
  discovery on the decoy-calibrated grouping (known offsets and already learned offsets excluded,
  both signs) and, if it learns new offsets, repeats the calibration. The calibration block is
  now a function; with --offset-rounds 1 the synthetic end-to-end run gives byte-identical stdout
  and census_features.tsv to the previous code. Synthetic run with 3 rounds: round 2 found no new
  offset (there the +126 ions stay absorbed, as adduct_multi keeps a nonzero cutoff), no error.
* Expected on the real IgG runs (from the band lists, not yet run): +126.09 on 4 calibrated
  pairs per run, all within 0.05 min. Next: the seven runs with --offset-rounds 2 against the
  report-mode baseline (confident species, FLD TV, 30-50 ppm ratio) before changing the default.

## 2026-12-04 (23): --offset-rounds 2 on the seven runs (jobs 50814493-99, commit 72d482b)

* Round 2 learned nothing in fetuin 2-AB, IFN-b 2-AB, ProA a, ProA b and PXD078897; their results
  are unchanged (all six FLD tables byte-identical to the report-mode tables).
* IgG Ring14: round 2 learned +190.0360 (6 parents), +126.0922 (5), +188.0832 (4). 30-50 ppm
  ratio 2.34 -> 2.32 (target 14 -> 10, decoy 6.0 -> 4.3); without systematic families 1.54 ->
  1.07. Confident species 33 (unchanged); FLD unchanged.
* IgG ctr: round 2 learned 11 offsets at k = 3: +126.0926 (6), +143.0322 (4), +57.0205,
  +100.9427, +125.0758, +133.1067, +144.9795, +188.0826, +212.9713, +226.0184, +234.0496 (3
  each). 30-50 ppm ratio 1.62 -> 0.99 (target 15 -> 6, decoy 9.2 -> 6.1); 15-30 2.20 -> 2.42.
  Species 413 -> 375. Confident species 33 -> 27 (q <= 0.01: 15 -> 5); FLD unchanged (26 glycans
  in 23 peaks, TV diff -0.001).
* Problem seen: two of the ctr offsets are composites learned from ion forms acting as parents.
  +125.0758 and +133.1067 have parents 1874.6631, 2036.7192, 2198.7739, which are G0F, G1F and
  G2F + 100.94 (the learned +100.9427 ion), and 100.9427 + 125.0758 = 226.0185 (learned
  +226.0184), 100.9427 + 133.1067 = 234.0494 (learned +234.0496). Round 2 excludes known and
  earlier learned offsets but not sums of offsets learned in the same round.
* Not explained: the drop in ctr confident species (33 -> 27, q <= 0.01 15 -> 5).
* Side note: the figure script gave shuffle p 0.1258 for IFN-b 2-AB, the census log gives 0.1228
  from a byte-identical table (other runs agree). Likely rounding in the TSV; not checked.
* Decision: default stays --offset-rounds 1 until the composite offsets and the ctr q drop are
  understood.

## 2026-12-04 (24): the ctr confident-species drop, and two fixes to discovery

* compare_confident.py (report vs rounds2, IgG ctr): all 6 species confident only in report mode
  became learned ion forms in round 2; none was lost otherwise (the reverse list is empty).
  - 4 via +57.0205: 1830.7434 Hex3HexNAc5, 1992.7970 Hex4HexNAc5, 2445.9478 Hex5HexNAc5NeuAc1,
    2737.0422 Hex5HexNAc5NeuAc2 (RFMS). +57.0215 is HexNAc minus dHex (1.0 mDa from the learned
    value): these are biosynthetic neighbours of FA2, FA2G1, FA2G2S1 and FA2G2S2, read as ion
    forms. known_offsets excluded one and two residues but not one residue in place of another,
    contrary to discover.py's stated intent.
  - 2 via +100.9427: 2198.7738 and 2036.7192, read before as free-end Hex7HexNAc3dHex1NeuAc1 and
    Hex6HexNAc3dHex1NeuAc1 with Na isobar flags, co-eluting with G2F and G1F to 0.000 min. Ion
    forms by this evidence; not identified.
* Band after round 2 (ctr): 6 species, no recurring difference; Ring14: 10, recurring +45.06,
  +102.08, +135.92 (x2 each).
* Fix 1: known_offsets adds residue swaps (|a - b| for the five residues, both signs:
  15.9949, 41.0265, 57.0215, 88.0160, 104.0110, 129.0426, 145.0375, 161.0324). Test added.
* Fix 2 (composite offsets, entry 23): an accepted offset loses the parents that are children at
  another accepted offset (ions of ions), repeated until stable; offsets left below the
  threshold are dropped. Synthetic test: ions at +100.94 and on them +125.08 give +100.94 and
  +226.02, not +125.08. Effect on the polymer-ladder control: its step is no longer learned even
  without the glycan restriction (rungs are ions of ions); the test now checks it is the top
  candidate. 131 pass; synthetic end-to-end output unchanged except timing lines.
* Both fixes also apply to round 1, so all seven runs need rerunning (default and --offset-rounds 2).

## 2026-12-04 (25): fixes on the seven runs, default (fix1, jobs 50815442-48, commit cfa0afa)

* All six FLD tables, default and --offset-rounds 2, are byte-identical to the report-mode tables.
* Default (one round): every run gives the same learned offsets, confident species and 30-50 ppm
  ratios as before the fixes (fetuin 56 / 0.88, IFN-b 2-AB 35 / 0.00, ProA a 69 / 1.26, ProA b
  91 / 1.12, IgG ctr 33 / 1.62, Ring14 33 / 2.34, PXD078897 90 / 1.89). One change: in Ring14
  the decoy count at k >= 3 fell from 0.3 to 0.0, so the threshold moved from k = 4 to k = 3;
  the same six offsets were learned.
* --offset-rounds 2 band lists (band3050_fix.txt): IgG ctr 7 band species, no recurring
  difference (rounds2 before the fixes: 6); Ring14 8, recurring +45.06 and +102.08 (x2 each)
  (before: 10). Logs of the fix2 jobs not yet received (upload limit 20 files).

## 2026-12-04 (26): --offset-rounds 2 after the fixes (fix2, jobs 50815449-55)

| Run | round-2 offsets | confident (1 round -> 2) | q <= 0.01 | 30-50 ratio | without families |
|---|---|---|---|---|---|
| Fetuin, IFN-b 2-AB, ProA a, ProA b | none | unchanged | unchanged | unchanged | unchanged |
| IgG ctr | 8 | 33 -> 31 | 15 -> 15 | 1.62 -> 1.13 | 1.58 -> 0.97 |
| IgG Ring14 | 5 | 33 -> 32 | 19 -> 19 | 2.34 -> 1.92 | 1.54 -> 1.25 |
| PXD078897 | 1 (+187.0845) | 90 -> 84 | 83 -> 71 | 1.89 -> 1.89 | 1.63 -> 1.69 |

* IgG ctr round 2 learned +126.0926 (6), +143.0322 (4), +100.9427, +144.9795, +188.0826,
  +212.9713, +226.0184, +234.0496 (3 each); the composites +125.0758 and +133.1067 and the
  residue swap +57.0205 are gone, as intended. Ring14: +190.0360 (6), +126.0922 (5), +188.0832 (4),
  +100.9434, +135.9206 (3 each). FLD unchanged everywhere.
* PXD078897: +187.0845 on 3 parents (1545.6072, 1221.5026, 1383.5556). HexNAc + dHex - Hex =
  187.0845 exactly: a two-step residue change, so possibly biosynthetic neighbours again (not
  covered by the single-swap exclusion). Cost: 6 confident species, 12 at q <= 0.01. Not checked
  which species were lost.
* Decision: default stays one round. Next: compare_confident on PXD078897 (1 vs 2 rounds) to see
  whether the lost species are glycans at +187.0845.

## 2026-12-04 (27): PXD078897 losses are two-step residue changes; exclusion widened

* compare_confident (fix1 vs fix2, PXD078897): all 6 lost species became learned:+187.085 ion
  forms: 1732.6910 Hex4HexNAc3dHex1 and 1570.6394/1570.6400 Hex3HexNAc3dHex1 (q 0.0000-0.0087),
  2592.0052, 3539.3293, and 2883.0986. 1732.69 - 187.0845 = 1545.61 (Hex5HexNAc2) and
  1570.64 - 187.0845 = 1383.56 (Hex4HexNAc2): HexNAc + dHex - Hex, biosynthetic neighbours.
* Fix: known_offsets now excludes every composition change of up to three residues (counts -3..3
  over Hex, HexNAc, dHex, NeuAc, NeuGc; 90 offsets in 2.5-400 Da), replacing the separate
  one-residue, two-residue and swap lists. Checked against all ion forms learned in the IgG and
  ProA runs: nearest residue change 24.3 mDa (+234.0496) and 58.0 mDa (+144.9795), all others
  > 0.9 Da, so none is excluded (tol 5 mDa). Tests added (132 pass); synthetic end-to-end output
  unchanged.
* scripts/slurm/collect.sh TAG [BASE]: logs, FLD tables, band lists and confident-species
  comparisons in one archive.

## 2026-12-04 (28): --offset-rounds 2 after the residue-change exclusion (fix3, jobs 50816266-72, commit 8c2dbd2); default set to 2

* FLD tables byte-identical in all six runs. 2-AB, ProA and PXD078897 unchanged against one round
  (PXD078897 90 confident, 83 at q <= 0.01; +187.0845 no longer learned).
* IgG ctr: round 2 learns the same 8 offsets as fix2. Confident 33 -> 31; q <= 0.01 15 -> 15;
  30-50 ppm ratio 1.62 -> 1.13; without systematic families 1.58 -> 0.97. The 2 species lost are
  2198.7738 and 2036.7192 (read before as free-end Hex7HexNAc3dHex1NeuAc1 / Hex6HexNAc3dHex1NeuAc1
  with 2Na isobar flags), now +100.943 ion forms of G2F and G1F, co-eluting to 0.000 min.
* IgG Ring14: round 2 learns +190.0360, +126.0922, +188.0832, +100.9434, +135.9206. Confident
  33 -> 32; ratio 2.34 -> 1.92; without families 1.54 -> 1.25. Lost 3: the same +100.943 free-end
  readings (2036.7168, 1874.6650, 2198.7704). Gained 2 at the q edge with large errors:
  2007.7716 Hex7HexNAc4(C3H9N-RA) -3.73 ppm q 0.0425 and 2305.8812 Hex3HexNAc6NeuAc2(NH3-RA)
  +4.52 ppm q 0.0496 (q 0.085 and 0.102 with one round), co-eluting with G0F and G2F. Their
  q moved because the species set changed; they are not checked as real.
* Decision: --offset-rounds default 2. Grounds: no change outside the IgG runs, FLD unchanged,
  the IgG band excess largely explained (family-filtered 0.97 and 1.25), and every species it
  removes is a free-end reading co-eluting exactly with a major glycan at a recurring offset.
  Open: Ring14 still 1.92 before the family filter (+45.06 and +102.08 x2 in the band), and the
  two edge species above.

## 2026-12-04 (29): PXD078897 30-50 ppm band (fix3 band list)

* 12 band species, 9 co-eluting with a confident glycan, no recurring mass difference. The two
  strongest (2701.0810, 2.6e7; 1625.5758, 2.5e7, both at 22.4 min) carry Na/K/NH4 adduct ions of
  their own but their protonated mass is 38.7 and -32.6 ppm from the nearest target.
* Offsets from the nearest target cluster near -53 to -55 mDa (1625.58, 1787.63) and +53 to +54 mDa
  (1769.69, 1730.71), and near +78 to +81 mDa (2200.90, 2078.86, 1972.79, 2054.85); not identified.
* Mass-only search (any library composition x end group, 0-3 Na/K/NH4 exchanges up to 4, +/- H2O,
  NH3, CO2 or HCOOH, 0-2 13C): every one of the 12 fits something within 3 ppm, mostly within
  1 ppm. The search space is too large for these fits to mean anything; no identification claimed.
* Poisson tail of the target count against the decoy mean: 30-50 ppm 12 vs 6.3, P = 0.028;
  15-30 ppm 25 vs 13.0, P = 0.002. For comparison after two rounds: IgG ctr 30-50 7 vs 6.2,
  P = 0.43; Ring14 8 vs 4.2, P = 0.064.
* Hypothesis (untested): the file is a no-SPE sample (name "noSPE"), so salts and reagent are
  not removed; multi-cation adduct species and reagent-derived compounds (m/z 313.1659, the RFMS
  tag formula, 3.0e9) crowd the glycan mass range. Possible test in the same deposit: MS110
  SPE_ED (3 files) vs noSPE (2 files); their sample and label are not yet confirmed.

## 2026-12-04 (30): PXD078897 SPE test, setup

* PRIDE sample processing protocol (harvested metadata): RFMS-labelled glycans are cleaned on an
  in-house microSPE column (5 mg Spe-ed NH2 aminopropyl sorbent; wash 1% FA in 90% ACN; elute
  200 mM ammonium acetate pH 7 in 5% ACN; recovery about 60%). So "SPE_ED" in MS110 file names
  most likely means this Spe-ed cleanup, and MS113 "noSPE" means it was skipped. Per-file
  descriptions are in DataDescription.xlsx in the deposit (not yet read).
* Test planned: MS110_SPE_ED_1uguL_01 vs MS110_noSPE_1uguL_01 (same sample series), census with
  identical settings, compare the 15-30 and 30-50 ppm exchangeability. Prediction if the noSPE
  hypothesis holds: excess in noSPE, near 1 with SPE.
* scripts/pride_fetch.py (PRIDE API file list and download with size check; not testable from
  here, the API is blocked in this sandbox) and scripts/slurm/convert_raw.sbatch
  (ThermoRawFileParser, indexed centroided mzML).

## 2026-12-04 (31): PXD078897 MS110 holds no MS spectra

* pride_fetch: the project lists 455 files; 6 match 'MS110_|DataDescription'. Downloaded
  MS110_SPE_ED_1uguL_01.raw (25,224,565 bytes) and MS110_noSPE_1uguL_01.raw (25,293,817 bytes),
  both matching PRIDE. DataDescription.xlsx (764,440 bytes) came over FTP after HTTPS refused;
  pride_fetch now retries HTTPS then FTP and keeps a file only on a size match.
* DataDescription.xlsx is an index of file names per figure (as images): MS110 sits under
  "Tests of glycan SPE recovery"; MS113 (the run used so far) under "Fig. 5F, S5, S6: Column
  temperature in labeled glycan HILIC separations". No sample, label or gradient is given for MS110.
* ThermoRawFileParser: "Empty RAW file, no output will be produced". thermo_channels: both MS110
  files have one MS device with 0 spectra (scans 1-0), a Vanquish pump pressure channel and a
  Dionex FLD-3400RS Emission_1 trace (27,001 points, 0-45 min). SPE recovery was measured by FLD
  only, so MS110 cannot test whether skipping SPE explains the MS113 ppm-band excess.
* convert_raw.sbatch now continues past a failed file and reports it.

## 2026-12-07 (32): PXD078897 DD033 additive set, acquisition check

* No other PXD078897 file names SPE, so the SPE-cleanup test cannot be run in this project.
* DD033 (aflibercept glycans, "Fig. 2: effects of additive"), replicate 01 of five additives
  (AmAc, AmDFA, FA, DFA, AmF) downloaded; byte counts match PRIDE. FA run (thermo_channels): MS
  26,607 spectra 6.00-51.00 min; Vanquish pump pressure; FLD-3400RS Emission_1 30,601 points
  0-51 min. So DD033 pairs MS with FLD.
* run_summary (MS1 / MS2 scans; MS1 time; median MS1 spacing):
  AmAc 3,789 / 18,849, 6-51 min, 0.71 s; AmDFA 3,741 / 18,604, 6-51, 0.71 s;
  FA 4,446 / 22,161, 6-51, 0.61 s; DFA 4,637 / 19,003, 4-51, 0.71 s;
  AmF 12,045 / 10,631, 6-51, 0.13 s. AmF was acquired with a different MS1 cadence, so it is
  not a like-for-like run for MS1 mass-error or exchangeability comparisons until its method
  (resolution) is known. MS1 TIC is near flat in all runs (background dominated); FA and DFA
  rise at 47-50 min. The window will be set from the FLD (fld_export.sbatch, trace_summary.py).

## 2026-12-07 (33): DD033 FLD profiles and census window

* fld_export (thermo_channels + trace_summary): Emission_1 maximum above baseline per minute.
  Injection front 1-3 min in every run (1.0e8-1.8e8). Glycan peaks of 1e6-4e7 from 6-9 min to
  27 min, smaller peaks (1e5-3e6) to 42-45 min, then a rise at 47-48 min in all five runs
  (3.6e5-4.1e6) that is taken as the wash. Strong early peaks start at 6 min (AmAc), 7 (AmDFA),
  8 (DFA), 11 (AmF) and 13 min (FA), so elution shifts with the additive.
* dd033_set.sh: census of the five runs with one window (6-46 min; MS starts at 6 min), RFMS,
  noise 3000, max shift 10 (as MS113), --lag auto with the FLD trace; dd033_gather.sbatch runs
  after all five and packs logs, FLD tables and 15-30 / 30-50 ppm band lists into one archive.

## 2026-12-07 (34): the lab's RFMS glycan list (PXD078897)

* RFMS_Glycans_PrecursorDatabase.xlsx: two sheets, "164 mammalian N-glycans" (492 rows) and
  "71 bovine plasma N-glycans" (213 rows); each composition at [M+H]+, [M+2H]2+ and [M+3H]3+
  only, with no Na, K, NH4 or other carrier forms. Converted to
  data/catalog/pxd078897_rfms_glycan_db.tsv (Fuc written as dHex).
* Their m/z values sit a constant 3.24 mDa (median, range 3.19-3.30) below ours in neutral mass
  at every charge, so 0.6-6.2 ppm low (largest at small m/z). Ours follow from C17H21N5O net
  for RFMS (HexNAc1 [M+H]+ 533.2718 vs their 533.2686); the cause of their offset is not known.
* Inside the census search space (Hex 3-9, HexNAc 2-6, dHex 0-1, NeuAc 0-4, NeuGc 0-1):
  106 of 164 mammalian compositions; outside: HexNAc > 6 (45), Hex > 9 (10), Hex < 3 (8),
  HexNAc < 2 (2). Bovine: 60 of 71 inside; outside Hex < 3 (6), HexNAc < 2 (2), NeuAc > 4 (3),
  NeuGc > 1 (2).
* scripts/db_overlap.py compares confident species with the list; dd033_gather runs it.

## 2026-12-07 (35): DD033 additive set, replicate 01 (census with FLD)

* Five runs, one window (6-46 min), RFMS, noise 3000, max shift 10, --lag auto; commit fbcd7f2.
  Logs and band lists in data/results/dd033_base; key numbers in digest.tsv (census_digest.py).
* FLD-to-MS lag +0.006 to +0.013 min, Pearson r 0.932-0.978 with the RFMS glycan ion current.
* Depth depends on the additive. Strongest protonated feature of Hex5HexNAc4NeuAc1: AmAc 3.98e7,
  DFA 6.31e7, FA 1.35e8, AmDFA 2.39e9, AmF 2.58e9 (AmF acquired differently). Features / species /
  confident: AmAc 79/33/24, FA 105/38/20, DFA 157/55/36, AmDFA 709/199/91, AmF 944/293/146.
  Confident share of feature intensity: AmAc 21.5%, FA 20.0% (rest mostly small ions at 6-11 min
  and in-source fragments), DFA 86.4%, AmDFA 89.9%, AmF 88.4%.
* FLD validation (TV distance to FLD, protonated / all assigned; difference with 95% bootstrap):
  AmAc 0.119/0.103, +0.015 (-0.010, +0.044); AmDFA 0.073/0.077, -0.004 (-0.021, +0.009);
  FA 0.136/0.110, +0.026 (-0.003, +0.119); DFA 0.094/0.139, -0.045 (-0.072, +0.020);
  AmF 0.106/0.110, -0.004 (-0.021, +0.018). No interval excludes 0. Shuffle p: 0.0686, 0.0002,
  0.0016, 0.0010, 0.0002. Sialic-acid slope (protonated): -0.095, -0.111, -0.050, +0.005, +0.012.
* Exchangeability, target vs decoy mean (Poisson upper tail): AmAc 0 vs 0.3 and 0 vs 0.0;
  FA 0 vs 0.7 and 0 vs 0.8; DFA 2 vs 1.4 (P 0.41) and 4 vs 0.9 (P 0.014); AmDFA 16 vs 6.5
  (P 0.0012) and 9 vs 2.2 (P 0.0005); AmF 22 vs 9.6 (P 0.0004) and 15 vs 4.0 (P < 0.0001).
  The excess appears in the deep runs with or without ammonium (DFA has none); the shallow runs
  have no band species at all, so they cannot test it.
* Band species seen in more than one run: neutral 1787.63 (AmDFA -30.5 ppm, DFA -32.6, AmF -31.2;
  894.82 z=2 also among the strongest unassigned), 1625.58 (AmDFA, AmF), 1202.41 (AmDFA, AmF;
  1186.51 below a co-eluting confident Hex5HexNAc4dHex1NeuAc1), 2555.02 (AmDFA once, AmF at four
  times). Unidentified.
* Learned offsets differ by additive: DFA +161.9471 Da on 4 parents (mass defect -0.053, so F,
  Na/K or another heavy element is likely; no formula assigned); AmF +45.0615 Da on 7 parents
  (C2H7N is 45.0578, 3.7 mDa away); AmF band partners at +46.05 Da recur three times.
  Hypotheses only; replicates 02 and 03 test whether each recurs.

## 2026-12-10 (36): DD033 replicates 02 and 03; Ca adducts read as false compositions; adduct direction

* Replicates 02 (jobs 50888327-31) and 03 (50888333-38), commit 3bb29b8, same settings as 01;
  logs in data/results/dd033_base_r02, _r03. Replicate 01 run twice (jobs 50881442-46 and
  50881538-42): identical digests.
* Reproducible across the three replicates (features / confident / confident share %):
  AmAc 79-83 / 19-24 / 21.5-23.9; AmDFA 703-718 / 91-96 / 89.9-90.7; FA 102-124 / 20-22 /
  19.8-35.3; DFA 157-200 / 36-46 / 86.4-90.3; AmF 944-976 / 118-146 / 75.4-88.4.
* Exchangeability pooled over replicates (target vs decoy mean; Poisson upper tail):
  AmDFA 42 vs 18.0 (P 9.7e-7) and 28 vs 6.4 (P 2.6e-10); AmF 65 vs 28.9 (P 5.5e-9) and 44 vs
  12.1 (P 1.3e-12); DFA 3 vs 2.7 (P 0.51) and 9 vs 2.5 (P 0.0011); AmAc 0 vs 0.5 and 1 vs 0.0;
  FA 0 vs 3.2 and 0 vs 2.9.
* Summing all assigned ions vs protonated only (TV difference, 95% bootstrap): every interval
  of the 15 runs includes 0. Shuffle p <= 0.05 in 12 of 15 runs (AmAc 0.069, 0.035, 0.084;
  FA_03 0.174).
* DFA learned offsets in all three replicates: +161.9471 (4 parents), +161.9480 (5), +161.9485
  (4); +279.9310 (4) and +279.9320 (3) in 02 and 03; +397.9158 and +397.9154 among candidates.
  Steps of 117.984 Da = CHF2COONa (sodium difluoroacetate, 117.98424), on 2(Na - H) =
  43.96388: computed 161.94812, 279.93236, 397.91660 (observed within 2.0 mDa). So the ions
  are [M + 2Na + n CHF2COONa]2+ (read as 2H), n = 1-3: sodium difluoroacetate clusters.
* AmF +45.06: learned in 01 (45.0615, 7 parents) and 02 (45.0581, 9; a second cluster at
  45.0616 on 5 parents); candidate only in 03 (45.0643, 2). C2H7N is 45.0578. Not settled.
* FA: species read as free-end or NH3-RA compositions at -6 to -10 ppm with q 0.000-0.013 are
  the [M+Ca]2+ ions of RFMS glycans read as 2H: 2280.8102 - 2242.8633 (Hex5HexNAc4NeuAc1),
  2717.9624 - 2680.0155, 2077.7301 - 2039.7834 (Hex5HexNAc3NeuAc1), 2239.7827 - 2201.836, all
  37.946-37.947 Da apart; Ca - 2H = 37.94694 (the only formula within 2 mDa of 37.9463 among
  C, H, N, O plus up to two of F, Na, K, S, P, Cl, Ca, Mg, Fe, Zn, Cu other than FMg H-5).
  2077.73 is a confident false call in all three FA replicates. In FA_02 the Ca forms are
  stronger than the protonated ions, so grouping (stronger species = molecule) cannot absorb
  them; offset discovery then learned -37.9462 on 4 parents with the Ca forms as parents and
  absorbed the real RFMS glycans into them (Hex5HexNAc4NeuAc1 missing from FA_02's list); the
  4 false species were also the mass-recalibration anchors. Without Ca as a carrier, a weaker
  Ca form is read as K (K - H is 9 mDa above Ca - 2H, about 4 ppm).
* Change (default unchanged): Ca added as an exchange carrier (40Ca - 2H, --carriers ...,Ca),
  and group_species(adduct_by_mass=True) / --adduct-direction mass lets an adduct relation hold
  when the heavier adduct species is the stronger one, so the lighter protonated reading stays
  the molecule. Tests added (136 pass). To be tested on all FLD runs before any default change.
* db_overlap.py read the first listed match, which can be a flagged or other-end-group reading;
  it now takes the first unflagged RFMS reading. The 02/03 db_overlap.txt files were wrong and
  are not kept.

## 2026-12-10 (37): first test of --carriers Na,K,NH4,Ca --adduct-direction mass (tag mass)

* DD033, 15 runs (jobs 50935610-37, commit 4a17274); logs in data/results/dd033_mass. The 7
  fld_set runs came back without logs (collect.sh copied only band3050.txt); collect.sh now
  looks for logs in ~/GlyVerity and ~ and no longer stops at the first failed step.
* FA fixed: no free-end or NH3-RA species among the strongest in any replicate,
  Hex5HexNAc4NeuAc1(RFMS) present in all three, -37.946 no longer learned, recalibration
  anchors only RFMS glycans. FA_02 TV(protonated) 0.321 -> 0.283, shuffle p 0.0498 -> 0.0004.
* AmF made worse: confident share 88.4 / 75.4 / 79.0% -> 78.5 / 51.5 / 66.6%; TV(protonated)
  0.106 / 0.160 / 0.117 -> 0.162 / 0.364 / 0.170. In AmF_02 the strongest glycans
  (2242.86 Hex5HexNAc4NeuAc1 at 2.59e9, also 2388.92 and 2533.96) left the confident list:
  the reverse rule let weaker species take in stronger glycans. Likely route (hypothesis): an
  NH4+ exchange equals an NH3 loss (17.02655 Da), so a glycan reads as the NH4 adduct of its
  own NH3-loss fragment when the fragment's own reading misses its family cutoff; dense
  multi-cation offsets give further chance pairings. A unit test reproduces the NH3 route.
* DFA: confident 36/46/44 -> 32/41/38; summing all assigned ions now moves MS away from FLD
  (TV difference -0.072, -0.085, -0.095; intervals exclude 0 in 02 and 03).
* Change: the reverse direction is limited to one Na+, K+ or Ca2+ with no isotope error
  (labels 1Na, 1K, 1Ca); NH4 and mixtures keep the intensity rule. Default unchanged.

## 2026-12-10 (38): second test (tag mass2: reverse only for 1Na, 1K, 1Ca), commit 2cefdc0

* DD033 (jobs in data/results/dd033_mass2): AmAc, AmDFA, AmF back to the baseline numbers
  (AmF confident 146/130/121, confident share 88.4/75.4/79.0%); FA keeps the gain from entry 37.
  DFA confident 36/46/44 -> 32/41/39 with confident share 86.4/90.3/89.9 -> 89.6/93.5/93.0%:
  the lost species include sodium forms read as compositions, e.g. DFA_02 base had
  1567.5895 Hex4HexNAc3NeuAc1(NH3-RA) q 0.000, which is Hex5HexNAc2(RFMS) 1545.6076 + 21.982
  (Na - H); in mass2 it joins Hex5HexNAc2, whose intensity goes 1.28e7 -> 2.74e7.
  DFA summing now moves MS away from FLD: TV difference -0.072, -0.079, -0.088 (intervals
  -0.108/+0.005, -0.110/-0.013, -0.134/-0.007).
* fld_set (7 runs; logs in data/results/fld_set_mass, fld_set_mass2, now complete):
  IgG ctr confident 31 -> 34 and Ring14 32 -> 35: the three free-end species flagged isobar:2xNa
  that fix3 had grouped as +100.943 ion forms came back. Cause: with Ca in every mixture,
  Ca + 2Na + NH4 with two 13C steps (100.945) became a known offset within 5 mDa of +100.943,
  so discovery no longer learned it. MS113 92 vs 90: gains Hex5HexNAc4NeuAc1(RFMS) 2242.86
  (fix3 had it as an in-source fragment), loses 1732.69 Hex4HexNAc3dHex1(RFMS) and others.
* Change: Ca enters only alone (one Ca, no mixtures; layers.SINGLE_ONLY). The nearest known
  offset to +100.943 is again 10.0 mDa away, as with the default carriers. 138 tests pass.

## 2026-12-10 (39): third test (tag mass3: Ca alone, reverse for 1Na/1K/1Ca), commit 470f806; new defaults

* All 22 runs on 470f806 (logs and digests in data/results/fld_set_mass3, dd033_mass3).
* Against the baselines (fix3 for the 7 fld_set runs, base for DD033):
  - IgG ctr and Ring14: confident 31 and 32, the same species as fix3 (compare_confident:
    nothing only in one); +100.943 learned again.
  - AmAc, AmF and AmDFA_01/02: the same numbers as baseline. AmDFA_03: species 187 -> 185,
    confident 96 -> 95, 15-30 / 30-50 ppm decoy means 5.5 / 2.6 -> 5.1 / 2.1 (targets unchanged).
  - FA: Ca false calls gone in all three replicates (entry 37); FA_02 TV(protonated)
    0.321 -> 0.283, shuffle p 0.0498 -> 0.0004.
  - DFA: confident 36/46/44 -> 32/41/39; Na forms read as compositions now join their
    protonated species (entry 38). Summing all assigned ions vs FLD: -0.067 (-0.103, +0.005),
    -0.075 (-0.108, -0.019), -0.083 (-0.130, -0.009).
  - IFN-b 2-AB: confident 35 -> 41 (q <= 0.01 unchanged at 3); TV(all assigned) 0.285 -> 0.221;
    Hex9HexNAc6NeuGc1 at 60.25 min (FLD share 0.000, MS 0.069 in fix3) no longer in the FLD
    table; Hex7HexNAc6dHex1NeuAc2 all-ions share 0.037 -> 0.139 (FLD 0.161).
  - Fetuin 2-AB: confident 56, FLD numbers unchanged. ProA_b: 91 -> 90 at q 0.05.
  - MS113 (no FLD): 90 -> 92. Gains Hex5HexNAc4NeuAc1(RFMS) 2242.86 (fix3: an in-source
    fragment) and three others; loses 1732.69 Hex4HexNAc3dHex1(RFMS) (now read as a -Hex-HexNAc
    fragment) and 1624.60 (free end group; now a 1Ca ion form). Not checkable without FLD.
* Decision: census_run defaults become --carriers Na,K,NH4,Ca and --adduct-direction mass.
  The library functions keep their old defaults; the earlier behaviour is
  --carriers Na,K,NH4 --adduct-direction intensity. This is the last method change before v0.1.

## 2026-12-11 (40): GPST000788 (own procainamide SLIM-Q-TOF data) located and checked

* 17 mzML (MOBILion Data Conversion Utility to .d, then MSConvert, per the GPST000788 MIRAGE
  sheet) from C:\glycan\procA\mzml, copied to ~/glyverity_data/raw/GPST000788/mzml.
* run_summary on the first three (Fet-ca, Fet-cb, Fet-cc, 2024-04-11/12): MS1 only, 677 scans,
  20.03-39.99 min, m/z 5.0-2000.0, median MS1 spacing 1.77 s. One spectrum per 1.77 s, so the
  ion-mobility frames are already summed into ordinary MS1 spectra; no drift-time dimension.
* gpst788_set.sh: census of all 17 with one setting (ProA, window 20-40 min, noise 100 as for
  the other Agilent Q-TOF run, default max shift), plus a gather job (logs, band lists, digest).

## 2026-12-11 (41): GPST000788 time ranges and glycan elution (xic_profile.py)

* Time held in each mzML (run_summary): 2024-04 fetuin runs 20.0-40.0 min; 2024-05/06 runs
  (fetuin, human and bovine transferrin, dextran) 0-45 min; 2023-12 and 2024-01 runs 5.0-40.0 min.
  All MS1, 1.77 s spacing. Five dextran ladder runs are left out of the census (GU calibrant;
  outside the N-glycan search space). Run table: data/catalog/gpst788_runs.tsv (12 sample runs).
* Protonated XIC (10 ppm, z 1-4) of six compositions, share of their summed signal per minute:
  - Fet-ca (2024-04): Hex5HexNAc4NeuAc2 29-32 min (21.9% at 30 min), Hex6HexNAc5NeuAc3 33-34 min
    (9.8% and 8.0%).
  - HTferin052124: Hex5HexNAc4 24-25 min (29.4% at 25), Hex5HexNAc4NeuAc1 27-29 min (38.4% at
    28), Hex5HexNAc4NeuAc2 31 min (2.6%).
  - Fetuin051724: Hex5HexNAc4 31-32 min (13.1% at 31); Hex6HexNAc5NeuAc4 18-19 and 24-29 min;
    Hex5HexNAc4NeuAc2 at most 0.3% in any minute.
  - OA_12142023 Fetuin: no clear peak; signal spread over 5-16 min, largest Hex3HexNAc4dHex1.
  In human transferrin the disialylated biantennary glycan is expected to dominate; here it is
  2.6% against 38.4% monosialylated. Possible causes, untested: mass error above 10 ppm in some
  runs, sialic-acid loss, or different sample handling. The census recalibration (max shift 6 ppm)
  and its anchors will show the mass error per run.
* First census pass uses the whole time range of each file as the window; final windows will be
  set from where the confident glycans elute.

## 2026-12-11 (42): GPST000788 first census pass: no confident species; data type to check

* 12 runs (jobs 50960385-96, commit 4de1ec0, whole-file windows, ProA, noise 100); logs and digest
  in data/results/gpst788_base. Confident species (q <= 0.05): 0 in 10 runs, 1 in 2 runs.
* Fet-ca: 677 scans -> 7219 features -> 56 species at 10 ppm, 2593 after family tolerances; the
  isf_sia family has 6419 target vs 6391.0 decoy relations (99.6% chance); recalibration skipped
  (3 anchors, 5 needed); strongest composition matches q 0.635-0.732. Feature counts range from
  160 (BFet052824) to 60341 (OA_2024_01_24 Fet).
* Hypothesis (untested): the mzML spectra are profile, not centroided (MOBILion conversion, then
  MSConvert without peak picking), so feature finding works on profile points. Other runs in the
  set were centroided (ThermoRawFileParser default, rainbow centroid=True). run_summary.py now
  prints the declared spectrum type, points per scan and the share of neighbouring points
  closer than 0.02 Da, to test this.

## 2026-12-11 (43): GPST000788 spectra: declared centroid, but dense

* run_summary: Fet-ca 677 MS1 scans declared centroid, median 4508 points per scan, 0.49 of
  neighbouring points < 0.02 Da apart; OA_2024_01_24 Fet 1185 scans, 16674 points, 0.66.
  DD033 FA_01 (ThermoRawFileParser centroids): 580 points per scan, 0.18. So the profile
  hypothesis (entry 42) is wrong as stated: the files are centroided, but with 8-29 times more
  points per scan. New hypothesis: each MS1 spectrum is a sum of ion-mobility slices, each
  centroided separately, so one ion appears as a cluster of near-identical centroids.
  Test: scripts/peek_spectrum.py prints the points around Hex5HexNAc4NeuAc2 (ProA, 2+,
  m/z 1221.9856) at 30 min in Fet-ca.

## 2026-12-11 (44): GPST000788 spectra are stacked profile slices on one m/z grid

* peek_spectrum, Fet-ca scans 337 and 338 (29.98 and 30.01 min), m/z 1221.90-1222.60: 263 and
  262 points. Every m/z value lies on one grid with 11.2 ppm steps (0.01365 Da here) and each grid
  value is repeated up to about 20 times, many with intensity 0. So each spectrum is many
  ion-mobility slices of profile data on a shared TOF grid, stacked and labelled centroid; the
  feature finder took each grid point as a peak. Neither hypothesis of entries 42-43 was right as
  stated (profile, yes; one cluster per ion of separate centroids, no: whole profiles repeated).
* Change (features.load_mzml_ms1, census_run --grid auto|on|off, --grid-merge-ppm 20): when the
  median share of exactly repeated m/z values in MS1 spectra exceeds 0.2, identical m/z values
  are summed, zeros dropped, each spectrum centroided with PeakPickerHiRes (signal_to_noise 0)
  and centroids within 20 ppm merged (noise can split one peak; the Q-TOF does not resolve
  peaks that close). Other files are untouched (true centroids rarely repeat an m/z exactly).
  Tests: tests/test_features_grid.py (simulated stacked slices: one main centroid per scan,
  per-scan error < 10 ppm, mean < 3 ppm; true centroids unchanged). 142 tests pass.
* Next: pilot on Fet-ca only, with the processed MS1 window written out and inspected at
  m/z 1222, before rerunning all 12.

## 2026-12-11 (45): GPST000788 pilot after grid collapse; mass error and peak width

* Pilot Fet-ca (commit dc707df, --grid auto): median share of repeated m/z 0.26, grid summed and
  centroided; 677 scans -> 290 features -> 166 species; recalibration skipped (0 anchors);
  0 confident species. Centroids of Hex5HexNAc4NeuAc2 (ProA, 2+) still split and move 20-50 ppm
  between scans.
* Summed profile, Fet-ca scans 335-341 (about 30 min), collapsed grid: monoisotopic peak of the
  expected m/z 1221.9856 has its maximum at 1222.0042 and an intensity-weighted centroid
  (1221.963-1222.059) of 1222.0146, +23.8 ppm; first isotope centroid 1222.5234, +29.6 ppm;
  spacing 0.5088. Width at half maximum about 0.074 Da (about 61 ppm); a shoulder runs to
  1222.16. So in this run the m/z scale is about +24 to +30 ppm off and peaks are about 60 ppm
  wide: outside the census tolerances (10 ppm match, anchors within 10 ppm, 20 ppm merge).
* The +24 ppm reading assumes the peak is Hex5HexNAc4NeuAc2, so it cannot calibrate the run.
  The dextran ladder runs acquired in the same sequences are an independent calibrant:
  scripts/dextran_cal.py measures error and FWHM for Hex(n)-ProA ions from the summed profile
  and fits error = a + b * (m/z / 1000). Simulated check (+24 + 3 * m/z/1000 ppm, 60 ppm FWHM):
  fit +25.01 + 2.07 * m/z/1000, residual sd 1.64 ppm.

## 2026-12-11 (46): GPST000788 m/z scale errors from the dextran ladders; global offset search

* dextran_cal on the five dextran runs (commit 967a839). The fitted lines are poor (residual sd
  61-96 ppm) because the strongest scan in each +/-150 ppm window is often another ion; read
  instead the ions that form a ladder (retention time rising with n, strong signal):
  - Dex5_051724: Hex2-Hex6 z=1 at 7.0-20.5 min: +140.9, +149.6, +132.3, +134.4, +148.3 ppm.
  - Dex5_052124: Hex2-Hex6 z=1 at 6.8-23.6 min: -23.7, -24.5, -24.4, -23.6, -24.4 ppm;
    Hex10/Hex11 z=2: -23.3, -24.1 ppm.
  - Dex041924 (acquired 2024-06-11): Hex2-Hex14 z=2 at 24.2-31.9 min: -54.4 to -126.4 ppm
    (median -79.9); z=1 Hex2-Hex10: -61.4 to -116.1 (median -96.7).
  - OA_12142023 Dextran: Hex2-Hex6 z=1 (1.3e6-1.8e7 counts): +25.7, -29.6, -77.7, -62.3, -75.1;
    no single offset.
  - OA_2024_01_24 Dex: no clear ladder (strongest signals 2e5).
  So the m/z scale of these mzML files is off by -125 to +150 ppm and differs between days;
  Fet-ca (2024-04, no dextran) read about +24 ppm on Hex5HexNAc4NeuAc2 (entry 45). This
  explains entry 41 (10 ppm XICs missed the main glycans in some runs). Cause not checked
  (instrument calibration on those days, or the conversion chain).
* New: fdr.estimate_mass_offset and census_run --mass-offset-search PPM (default 0, off). Signed
  errors of features (>= 2 isotopes) to the nearest target composition and to each odd-H decoy
  library within +/- PPM; the +/-5 ppm window where target count most exceeds the decoy mean
  gives the offset (median target error there); accepted only if Poisson p x (PPM/5) < 1e-3,
  excess >= 5, and the excess beats the largest excess of any decoy library against the others.
  Simulation (1500 targets, 800 noise masses): false acceptance 5 of 300 with no real glycans;
  offset found within 3 ppm in 9/87/100 of 100 runs with 10/20/40 real glycans at +60 ppm.
  Synthetic run at +80 ppm through census_run: centre +76, corrected by -80.1 ppm, then 40 of
  40 confident. Tests: tests/test_mass_offset.py (146 pass).

## 2026-12-11 (47): GPST000788 pilot 2 (offset search, merge 20/50): too few features

* Commit e4e8fd9, --mass-offset-search 200. Features: Fet-ca 290 (merge 20 ppm) and 187 (merge
  50), Fetuin051724 450, HTferin052124 189. No offset accepted (best windows: Fet-ca +127 and
  +26 ppm with 9 and 6 target matches; Fetuin051724 -114 ppm, 8 vs 3.2; HTferin +26 ppm, 5 vs 0.9;
  adjusted p 0.0095-0.73). Confident species 0, 0, 0, 1.
* With so few features the search has too little to work with. Feature finding links a centroid
  across scans within 10 ppm, while the grid-collapsed centroids of one ion move 20-50 ppm from
  scan to scan (entry 45), so most traces break. New option --trace-ppm (feature finding only;
  matching stays at --ppm), commit cef0a0f.
* To check later: strongest species are printed with z=1 at neutral masses 2150-3098 Da, above
  the m/z 2000 limit of these files for a 1+ ion.

## 2026-12-11 (48): GPST000788 pilot 3 (--trace-ppm 30/40): still no confident species; stop patching the mzML

* Commit 5313e98. Features: Fet-ca 274 (trace 30 ppm) and 277 (40), Fetuin051724 829,
  HTferin052124 346. Offset search accepted none (best windows +13, +20, -146, -2 ppm; adjusted p
  0.012-0.29). Confident: 0, 0, 0, 2 (the 2 are C3H9N-RA readings at 0.0 ppm, not ProA glycans).
* Correction to entry 47: "z=" in the strongest-species list is the number of charge states
  seen for the species (nz), not its charge, so z=1 at 2150-3098 Da is not a contradiction.
* Summary of entries 40-48: these mzML files (MOBILion Data Conversion Utility -> Agilent .d ->
  MSConvert) hold stacked ion-mobility profile slices on one m/z grid labelled as centroids,
  ions about 60 ppm wide whose grid-collapsed centroids move 20-50 ppm between scans, and m/z
  scale errors of -125 to +150 ppm that change by day (dextran ladders). Three changes made for
  them (grid collapse, offset search, trace tolerance) keep their tests and default to off or
  to no effect on normal files, but did not recover the glycans here. Next: go back to the
  Agilent .d folders of the same runs (on the user's OneDrive), check what they hold (MSPeak.bin
  centroids with the instrument's calibration, or profile only), and convert from there.

## 2026-12-11 (49): GPST000788 set aside for v0.1

* The Agilent .d folder of Fet-ca holds MSProfile.bin, MSScan.bin, IMSFrame.bin and
  DefaultMassCal.xml, and no MSPeak.bin, so there are no instrument centroids to read.
* MSConvert on the user's PC (the copy bundled with Skyline, ProteoWizard 3.0.24199, build
  2024-07-17) with --combineIonMobilitySpectra stopped with "Caught unknown exception" both with
  peakPicking vendor and with peakPicking cwt; no mzML written.
* Decision (as agreed before the test): GPST000788 is set aside for v0.1 and recorded as a known
  limit. Its mzML files are stacked ion-mobility profile slices with about 60 ppm wide peaks and
  day-dependent m/z scale errors of -125 to +150 ppm (entries 40-48); recovering glycans needs
  ion-mobility-aware processing or a reconversion with vendor centroiding and calibration.
  Remaining attempt, later: the newer MSConvert used for the deposit (4.0.26304, per the MIRAGE
  sheet), probably on the lab computer.
* The changes made for these files stay, with tests, and are off or without effect on other
  files: grid collapse (--grid auto acts only when > 20% of m/z values repeat exactly),
  --mass-offset-search (default 0), --trace-ppm (default = --ppm).
* Next: v0.1 packaging.

## 2026-12-12 (50): v0.1 step 1: the census becomes the `glyverity` command

* scripts/census_run.py moved to src/glyverity/cli.py (git mv, history kept); console script
  `glyverity = glyverity.cli:main` in pyproject.toml; scripts/census_run.py is now a thin wrapper,
  so the cluster scripts run unchanged. `glyverity --version` and the first line of every log
  give the package version. 146 tests pass; synthetic +80 ppm run gives 40/40 confident with
  --mass-offset-search 200 and 0/40 without (as expected: the offset exceeds 10 ppm).
* Remaining for v0.1: README (install, one worked example, outputs), per-run exchangeability
  status beside the q-values in the output table, the interface to LC-MS Data Processor,
  CHANGELOG, version 0.1.0, tag, Zenodo DOI.

## 2026-12-12 (51): v0.1 step 2: run status, census_run.tsv, GlyVAS targets; CI repaired

* Goal: put the exchangeability verdict beside the q-values and hand confident glycans to GlyVAS.
* src/glyverity/export.py: `band_status` gives "exchangeable" or "target excess in <band>" from
  the 15-30 and 30-50 ppm target and decoy counts (Poisson P < 0.01); `glyvas_targets` writes
  name, mz, glycan, rt_min, rt_max for `lcms-batch --targets` (GlyVAS 2.0.1).
* Every run now writes census_run.tsv (version, settings, counts, band P values, run status) and
  glyvas_targets.csv (q <= 0.05, one unflagged reading with the run's label, same rule as
  validate_fld); census_features.tsv gains a run_status column.
* Checks: synthetic run gives "run status: exchangeable" and 80 ions of 40 glycans in
  glyvas_targets.csv; GlyVAS `load_targets` reads the file; m/z agree with GlyVAS's own
  calculation within 5e-6 Da. tests/test_export.py: P = 0.00199 for 25 vs 13.0 decoys.
* CI on GitHub had failed since 2026-11-23 for two reasons unrelated to results: scipy was not a
  declared dependency (fdr.py imports it), and pytest 9 refuses pytest.approx on a list of
  (family, value) pairs in test_group_equivalence. scipy>=1.10 added to dependencies; the test
  now compares families exactly and values with approx. Clean venv with `.[dev]`: 140 passed,
  3 skipped (pyOpenMS tests skip); with `.[ms]`: 148 passed. ruff clean.
* Correction: the FLD-paired validation set is 21 runs (6 in fld_set, 15 in DD033), not 22;
  MS113 (PXD078897) has no FLD. README rewritten for v0.1 with that count.

## 2026-12-12 (52): v0.1.0 released

* GitHub release v0.1.0 (commit e2db6c2) archived by Zenodo: version DOI 10.5281/zenodo.25120041,
  concept DOI 10.5281/zenodo.25120040 (all versions). Record checked on zenodo.org: sole
  creator Ajayi, Oluwaseun O. with ORCID 0000-0003-0040-7217, resource type Software, open.
* README: DOI badge and Citation section; CITATION.cff: doi and both identifiers.
* Next (Phase 3): scope the 23 in-scope catalog datasets for the census.

## 2026-12-17 (53): Phase 3 screen of GlycoPOST for labelled released-N-glycan LC-MS

* Goal: answer "does the method generalise beyond four datasets?" by finding every public
  labelled released-N-glycan HILIC-MS dataset with raw files.
* PRIDE (474 harvested projects, data/catalog/pride_screened.csv): 7 projects flag a 2-AB, ProA,
  RFMS, 2-AA or InstantPC label in released/mixed/unclear categories; the two N-glycan HILIC-MS
  ones are PXD077477 and PXD078897, both already used.
* GlycoPOST search "HILIC": 73 projects (2026-12-17). Entry pages opened for 13 candidates:
  - Usable, added to datasets.csv: GPST000542 (RFMS serum, Orbitrap Elite, 6 raw),
    GPST000459 (RFMS serum, 4 raw; doi:10.1155/humu/7948771), GPST000114 (Garozzo lab RFMS
    serum and IgG, 8 raw, 2020; doi:10.1007/s10719-020-09947-7), GPST000707 (cat serum and IgG,
    2 mzML, label not stated).
  - Not usable: GPST000607 (one Waters .cmbx archive), GPST000716 and GPST000246 (no raw MS),
    GPST000600, GPST000274, GPST000308 (MALDI; 000309-000312 are the same series),
    GPST000202 (MALDI .xy plate spectra).
  - Not opened yet: GPST000647, 000362, 000138/000140/000141-000143 (goat milk, derivatives),
    000750 (PA label, RP), Wuhrer/Falck plasma sets (000449, 000400, 000313, 000351), 000252,
    000186, 000329.
* None of the new sets has an FLD trace. Three deposit the authors' own identification tables
  (GPST000542, 000459, 000114), which gives the Q5 test material: how many reported glycans are
  ion forms of other glycans.
* Catalog fix: the GPST000705 row had an unquoted comma in lc_mode (16 fields); merged.

## 2026-12-17 (54): Q1 entrapment test of the composition q-values

* Question: do q-values mean what they say? The exchangeability bands are a necessary check
  only; an entrapment search gives a direct estimate of the false discovery proportion (FDP).
* `--entrapment pent` (validation only; ordinary outputs unchanged): every target mass plus one
  pentose residue (C5H8O4, 132.04226 Da; xylose is absent from mammalian N-glycans) is searched
  together with the targets, with odd-H decoys built from the combined library. Discoveries at
  q <= 0.01 and 0.05 are split into target (N_T) and entrapment (N_E) by nearest library mass.
* FDP estimates from Wen et al., Nat. Methods 2025, 22, 1454-1463
  (doi:10.1038/s41592-025-02719-x): combined N_E (1 + 1/r) / (N_T + N_E), an upper-bound
  estimate under an equal-chance assumption, and the lower bound N_E / (N_T + N_E). The paper
  gives these as images (Eq. 1, 2); the text states the combined method reduces to the
  Elias-Gygi estimate at r = 1, which the form used here does (2 N_E / (N_T + N_E)). Check
  against the published Eq. 1 before the manuscript.
* r is estimated, not set to the library size ratio: chance matches of odd-H shifted species
  masses (not real glycans) to entrapment over those to targets, so r reflects library density
  where the observed species lie. Both r_eff and the size ratio are reported.
* Entrapment masses within 2 x ppm of any target are dropped so a true glycan is never counted
  as an entrapment hit. At 10 ppm with the 2-AB library this drops 519 of 1568 (33%), far above
  chance: pentose sits within 0.01-0.05 Da of differences between end groups (2-AB, free,
  C3H9N-RA, NH3-RA) combined with residue changes. Worth a sentence in Methods.
* Checks: tests/test_entrapment.py (pentose mass, coincidence drop, true hits give N_E = 0,
  entrapment hits counted, combined >= lower bound); 144 passed, 3 skipped, ruff clean.
  Synthetic 2-AB run (40 known glycans, 60 random background ions with isotopes): r_eff 1.24,
  q <= 0.01: 7 target, 0 entrapment; q <= 0.05: 40 target, 1 entrapment, combined FDP 0.044,
  lower bound 0.024.
* Cluster: fld_set.sh and dd033_set.sh with tag entr and `--entrapment pent`;
  scripts/slurm/entrapment_collect.sh gathers census_run.tsv rows (scripts/entrapment_table.py)
  and logs into one archive.

## 2026-12-17 (55): Q1 result: entrapment on all 22 runs

* Run: fld_set.sh and dd033_set.sh, tag entr, `--entrapment pent`, commit 060cf50 (all 22 logs
  confirm). Tables: data/results/entr/entrapment.tsv (per run, from census_run.tsv) and
  entrapment_pooled.csv (pooled); logs beside them.
* Per-run r_eff is unstable where few species give few chance matches (FA and AmAc runs:
  0-3 target chance matches, r_eff 6-14 or undefined). Pooled estimate therefore uses
  r = sum of entrapment chance matches / sum of target chance matches over the runs pooled.
* Pooled over 22 runs (q computed on the combined target + entrapment library):
  - q <= 0.05: 1250 target, 29 entrapment discoveries; r 1.41; combined FDP 0.039 (lower bound
    0.023, exact 95% interval 0.015-0.032; combined at the interval's top 0.055).
  - q <= 0.01: 990 target, 9 entrapment; combined FDP 0.015 (lower bound 0.009, interval
    0.004-0.017; combined at top 0.029).
  - Runs with status "exchangeable" (9): q <= 0.05 combined 0.028 (250 T, 4 E). Runs with
    "target excess" (13): 0.041 (1000 T, 25 E). The band excess does not show up as an
    entrapment excess among confident calls.
  - By label: 2-AB (2 runs) 1 E of 77 at 0.05; ProA (2 runs) 0 of 157; RFMS (18 runs) 28 of
    1045, combined 0.043.
* Reading: at q <= 0.05 the estimated FDP is below the nominal level overall, in both
  run-status groups and for each label. At q <= 0.01 the combined estimate (0.015) is above
  nominal while the lower bound (0.009) is below; with 9 entrapment hits the test cannot tell
  whether 0.01 holds. Single runs are too small to judge (e.g. IgG Ring14: 1 E of 20 at 0.01).
* Not yet known: what the 29 entrapment discoveries are (random coincidences, or unmodelled ion
  forms of real glycans). Next: print them per run with mass, rt, charges and nearest target.

## 2026-12-29 (56): list the entrapment discoveries

* Question: are the 29 entrapment discoveries of entry 55 random coincidences, or unmodelled
  ion forms of real glycans? A recurring mass difference to a real composition would mean the
  second, and would name the next ion form to model.
* With `--entrapment pent` each run now also writes entrapment_hits.tsv: one row per
  entrapment discovery at q <= 0.05 (combined search) with neutral mass, apex time, intensity,
  charges, ion forms, the entrapment composition and end group behind the match, the nearest
  original target with signed ppm, and the mass difference to it in Da.
* entrapment_collect.sh also gathers these files (one per run, named by set and run).
* Checks: 152 passed, ruff clean. Synthetic run: 1 entrapment discovery, a background ion
  (Hex8HexNAc4dHex1NeuAc3Pent1, C3H9N-RA, +7.6 ppm; nearest target 1.009 Da away), as built.

## 2026-12-29 (57): what the entrapment discoveries are

* Run: tag entr2, commit 34d1438 (all logs). Collected while 4 jobs were still running
  (fetuin 2-AB, IFN-b 2-AB, DD033 r03 DFA and r03 AmF: logs stop after the args line), so
  25 of the 29 discoveries of entry 55 are listed; the missing 4 are fetuin (1) and r03 AmF (3).
  Files: data/results/entr2/ (per-run entrapment_hits.tsv, entrapment_hits_annotated.csv).
* 12 of the 25 are explained by mass as O-acetyl (C2H2O, 42.010565 Da) forms of three abundant
  RFMS glycans, within 0.2-1.4 ppm, all in the deep DD033 runs (AmDFA, AmF), across replicates:
  - Hex5HexNAc4NeuAc1 + 1 acetyl (2284.873 Da), 3 of 3 AmDFA replicates, apex 15.1-15.2 min;
    parent at 20.9 min (r01 AmDFA).
  - Hex5HexNAc4dHex1NeuAc1 + 2 acetyl (2472.941 Da), AmDFA r02 and r03, 14.7-14.8 min; parent
    at 22.8 min (r01 AmDFA).
  - Hex5HexNAc4dHex1NeuAc2 + 2 acetyl (2764.037 Da), 7 hits in AmDFA r01-r02 and AmF r01-r02,
    17.7-20.7 min, two apexes about 1.4 min apart in AmF (17.7 and 19.1 min; isomers);
    parent at 29.5 min (AmDFA) and 27.5 min (AmF).
  The acetyl forms elute 6-10 min earlier than their parents in HILIC, as an added hydrophobic
  group would, and are about 0.2% of the parent intensity (log lines). They are real molecules
  outside the search space, which match pentose entrapment compositions by near-isobar (for
  2764: trap minus O-acetyl reading = -C +2N -O, 0.011 Da). The pentose itself is not present.
  Not yet shown: that the acetyl sits on sialic acid (O-acetyl-NeuAc). An MS2 oxonium ion at
  m/z 334.113 (NeuAc + C2H2O) would show it; MS2 in DD033 not yet checked.
* Not explained: 3379.25 Da (3 of 3 AmDFA replicates, 36.1 min), 2200.75 Da (both IgG RFMS
  runs, 16.4 min) and 7 single hits.
* Consequence for entry 55: the entrapment excess at q <= 0.01 is largely one unmodelled
  modification, not random coincidence. Removing the acetyl class from the count (an upper
  bound on the benefit of modelling it; not yet run): q <= 0.05 combined FDP 0.039 -> 0.023;
  q <= 0.01 0.015 -> 0.010.
* Next: (1) collect entr2 again for the 4 missing runs; (2) MS2 check for m/z 334.113 at the
  acetyl apexes; (3) if confirmed, add O-acetyl-NeuAc (0-2 per sialylated glycan) to the search
  space and rerun entrapment.

## 2026-12-29 (58): MS2 test of the O-acetyl reading

* Question: is the acetyl of entry 57 on sialic acid? O-acetyl-NeuAc gives oxonium ions at
  m/z 334.1133 (and 316.1027 after water loss; 699.2455 as O-acetyl-NeuAc-Hex-HexNAc); plain
  NeuAc gives 292.1027, 274.0921 and 657.2349. Expected if O-acetyl-NeuAc: 334 and/or 699 in
  MS2 of the acetyl forms, absent in MS2 of the parents (the control).
* scripts/ms2_precursor_ions.py: `--oacetyl` (that ion set), `--isotopes N` (precursor reported
  at M+1..M+N), `--rt LO HI`. Synthetic check: 334.1133 found in the acetyl precursor's MS2 and
  not in the parent's.
* scripts/slurm/oacetyl_ms2.sbatch: DD033 AmDFA and AmF, replicates 01-03 (acetyl forms,
  parents, 3379.25) and both IgG RFMS runs (2200.75); one archive.
* Caveat for reading it: DD033 may hold no MS2 (the script prints the MS2 count first). If the
  runs are MS1-only, the O-acetyl reading stays a mass-and-retention assignment.

## 2026-12-29 (59): MS2 result: the 2284.873 Da species carries O-acetyl-NeuAc

* Run: scripts/slurm/oacetyl_ms2.sbatch, commit 84bf5e7; outputs in data/results/oacetyl_ms2/.
  DD033 runs hold MS2 (AmDFA 18604-18646 spectra with a precursor; AmF 8868-10631). DDA did not
  select the acetyl forms in AmDFA; in AmF it did (4-10 spectra per acetyl form per replicate).
* Hex5HexNAc4NeuAc1 + 1 acetyl (2284.873 Da), AmF 01-03, 14 MS2 spectra at 16.56-16.85 min:
  m/z 316.1027 and 334.1133 (O-acetyl-NeuAc oxonium, with and without water loss) in 14 of 14;
  plain NeuAc 274.0921 and 292.1027 in 0 of 14; 699.2455 (O-acetyl-NeuAc-Hex-HexNAc) in 40-75%.
  Its parent Hex5HexNAc4NeuAc1 (2242.862 Da): 334.1133 and 316.1027 in 0 of 276 spectra, plain
  NeuAc ions in 85-100%. The fucosylated parents (2388.920, 2680.016) likewise show no
  O-acetyl ion in about 640 spectra. Conclusion: this species is the O-acetyl-NeuAc form.
* Hex5HexNAc4dHex1NeuAc1 + 2 acetyl (2472.941 Da), 13 spectra: no NeuAc ion of either kind
  (274, 292, 334 all 0; 316 in 2 of 13). Hex5HexNAc4dHex1NeuAc2 + 2 acetyl (2764.037 Da), 29
  spectra: plain NeuAc ions present (274 in 80-100%, 292 in 70-90%), 316 in 33-50%, 334 in 0.
  Both fit a di-O-acetyl NeuAc (oxonium 376.1238, 358.1133 after water loss), which the ion
  set did not include; next run adds 358.1133, 376.1238 and 741.2561.
* 3379.25: one MS2 spectrum each in AmF 02 and 03, at different times (31.6, 22.5 min);
  uninformative. 2200.75 (IgG): no MS2 selected in either run.
* entr2 collected a second time still has 18 of 22 runs: the four missing jobs (fetuin 2-AB,
  IFN-b 2-AB, DD033 r03 DFA and AmF; job ids 51592198, 51592199, 51592220, 51592221) all ran on
  node c5-8 and their logs stop after the args line. To check with sacct and resubmit.

## 2026-12-29 (60): di-O-acetyl-NeuAc confirmed; entrapment complete on 22 runs

* Run: scripts/slurm/diacetyl_ms2.sbatch, commit 402fe48, node c5-5 (c5-8 excluded: jobs there
  failed within 1 s at Python start, sacct FAILED for 51592198, 51592199, 51592220, 51592221).
  Outputs in data/results/diacetyl_ms2/. Ions added: 358.1133 and 376.1238 (di-O-acetyl-NeuAc
  oxonium, with and without water loss), 741.2561 (di-O-acetyl-NeuAc-Hex-HexNAc).
* Counts of MS2 spectra with each ion, AmF 01-03 pooled:
  - Hex5HexNAc4NeuAc1 + 1 acetyl (14 spectra): 334.1133 14, 316.1027 14, 699.2455 7;
    358.1133 0, 376.1238 0; plain NeuAc 0. One mono-O-acetyl NeuAc.
  - Hex5HexNAc4dHex1NeuAc1 + 2 acetyl (13): 358.1133 13, 376.1238 5; 334.1133 0; plain NeuAc 0.
    One di-O-acetyl NeuAc.
  - Hex5HexNAc4dHex1NeuAc2 + 2 acetyl (29): 358.1133 29, 376.1238 19, 741.2561 12; 334.1133 0;
    plain NeuAc 274.0921 27, 292.1027 23. One di-O-acetyl NeuAc plus one unmodified NeuAc
    (not two mono-O-acetyl NeuAc).
  - Parents Hex5HexNAc4dHex1NeuAc1 (249) and Hex5HexNAc4dHex1NeuAc2 (311): 334, 358, 376,
    699 and 741 all 0 of 560; plain NeuAc ions in 94-100%.
* entr2 recollected after rerunning the four c5-8 runs on other nodes: 22 of 22 runs; totals
  identical to entry 55 (q <= 0.05: 1250 T, 29 E; q <= 0.01: 990 T, 9 E). All 29 discoveries
  listed (data/results/entr2/). 13 of 29 are mono- or di-O-acetyl-NeuAc forms of three glycans
  (12 from entry 57 plus one more 2764.04 in r03 AmF). 3379.25 Da now recurs 4 times (AmDFA
  01-03, AmF 03), unexplained. Other new hits: 3208.20 (r03 AmF), 3172.15 (fetuin 2-AB).
* Without the O-acetyl class, pooled combined FDP: q <= 0.05 0.039 -> 0.021; q <= 0.01 0.015 ->
  0.010 (r 1.409). Upper bound on the gain; the measured value needs the search space extended.
* Next: add O-acetyl-NeuAc to the composition space (per sialylated composition, 1 or 2 acetyl
  groups) and rerun the entrapment test on the 22 runs.

## 2026-12-29 (61): O-acetyl-NeuAc in the search space (`--oacetyl`)

* Question: with O-acetyl forms searched, does the entrapment FDP at q <= 0.01 and 0.05 fall to
  the level entry 60 predicts (about 0.010 and 0.021), and what does the larger space cost in
  confident calls elsewhere?
* chemistry: MODIFICATION_FORMULA {"OAc": C2H2O}, COMPONENT_FORMULA/COMPONENT_MASS (residues +
  substituents). composition_mass, candidates.composition_formula and census.target_nominal use
  the component tables; RESIDUE_FORMULA/RESIDUE_MASS are unchanged, so the residue-difference
  relations (census) and series steps (fdr) are as before. composition_string orders OAc last
  (Hex5HexNAc4NeuAc1OAc1).
* cli `--oacetyl`: adds each NeuAc-containing composition with 1 and with 2 OAc (672 extra
  compositions for the default search); off by default, so default results are unchanged.
* export: O-acetyl compositions are left out of glyvas_targets.csv (GlyVAS has no OAc term).
* Checks: tests/test_oacetyl.py (C2H2O mass, name, RFMS Hex5HexNAc4NeuAc1OAc1 = 2284.8728 Da,
  isomer grouping), 155 passed, ruff clean. Synthetic 2-AB run with three O-acetyl glycans
  added (mono on A2G2S1, di on FA2G2S1, di on FA2G2S2): all three assigned with `--oacetyl` at
  q < 0.001; confident species 41 -> 43 of 99. Two of the three are isobaric with non-acetyl
  readings at other end groups (e.g. dHex1NeuAc1OAc2 with 2-AB vs NeuAc1NeuGc1 with C3H9N-RA),
  which the end-group flags resolve. One random ion gained an O-acetyl reading at q 0.013.
* Cluster: tag entr3, `--entrapment pent --oacetyl`, all 22 runs.

## 2026-12-29 (62): result of `--oacetyl`: calibrated q-values, but a sensitivity cost in 2-AB runs

* Run: tag entr3, `--entrapment pent --oacetyl`, commit 91f641e, 22 of 22 runs (all logs show
  the O-acetyl line). Files: data/results/entr3/ (per-run tables, hits, logs,
  entrapment_oacetyl_comparison.csv).
* Pooled entrapment, off (entr2) vs on (entr3):
  - q <= 0.05: 1250 T / 29 E, combined FDP 0.039 (95% top 0.055) -> 1298 T / 10 E, r 0.613,
    combined 0.020 (top 0.037).
  - q <= 0.01: 990 T / 9 E, 0.015 (top 0.029) -> 904 T / 2 E, 0.006 (top 0.021).
  The O-acetyl hits are gone; at both levels the estimate is now below nominal. Remaining
  entrapment hits (10) are single, unrelated masses; 3379.25 no longer appears at q <= 0.05.
* Confident species (q <= 0.05) 1321 -> 1343 over the 22 runs, but unevenly:
  - DD033 RFMS: mostly up (r03 AmF 118 -> 128, ProA b 90 -> 103 in fld_set).
  - fetuin 2-AB: 56 -> 26 species; FLD-validated 2-AB glycans 22 -> 12.
  - IFN-b 2-AB: 41 -> 34 species (FLD-validated 8 -> 11).
  Cause: the library grows from 1568 to 3824 target masses and the odd-H decoys within 10 ppm
  of a target that are removed grow from 1400 to 9404; in fetuin the pre-recalibration q count
  falls from 68 to 3. A uniform expansion dilutes the composition FDR in samples whose glycans
  are not O-acetylated.
* Reading: O-acetyl-NeuAc accounts for the entrapment excess (entry 55 to 60); searching it
  calibrates q at 0.01 and 0.05 in pooled data. A single FDR over the expanded space costs
  sensitivity where the modification is absent. `--oacetyl` stays opt-in.
* Next (proposed): group-wise FDR, with q computed separately for base compositions and for
  O-acetyl compositions (each against its own decoys), so the expansion cannot dilute the base
  space; then compare fetuin and DD033 again.

## 2026-12-29 (63): grouped composition FDR for the O-acetyl expansion

* Question: can O-acetyl forms be searched without the sensitivity loss of entry 62 (fetuin
  2-AB 56 -> 26 confident species), keeping the calibration gain?
* fdr.grouped_qvalues: q-values per target group. Group 0 (base compositions) is computed over
  all species with decoys from the base targets only, exactly as without the expansion, so the
  expansion cannot change a base q-value. Group 1 (O-acetyl compositions) gets its own odd-H
  decoys (those within ppm of any base or O-acetyl target removed) and is computed over the
  species not explained at least as well by the base space. A species takes the q of the group
  of its nearest target.
* cli: with `--oacetyl`, grouped FDR is the default (`--fdr-groups on`); `--fdr-groups off`
  gives the single joint FDR of entry 62. Band checks and run status use the base space.
  Entrapment runs the same grouped procedure: base targets + base pentose entrapment as group 0,
  O-acetyl targets + their entrapment as group 1; base entrapment masses within 2 x ppm of any
  O-acetyl target are dropped so an O-acetyl glycan cannot count as an entrapment hit.
* Checks: tests/test_grouped_fdr.py (base q identical with and without a 3x expansion;
  expansion hits get q <= 0.05), 157 passed, ruff clean. Synthetic 2-AB run with three O-acetyl
  glycans: no expansion 41 confident; joint FDR 43; grouped 42 (base 39 + O-acetyl 3). The two
  base calls that moved were O-acetyl glycans previously read as base compositions at another
  end group.
* Cluster: tag entr4, `--entrapment pent --oacetyl` (grouped), 22 runs; compare with entr2
  (no expansion) and entr3 (joint FDR).
