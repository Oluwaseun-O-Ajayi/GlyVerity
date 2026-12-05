# Phase 1: prior-art check

Status as of 2026-11-14. Each entry was checked against the publisher page, PubMed Central,
the preprint server or the project repository. "Pending" means the identifier has not yet been
confirmed and must not be cited until it is.

## Question asked of each tool

1. Does it assign glycan compositions from MS1 (LC-MS) data?
2. Does it estimate an error rate (decoys, FDR, q-values), and at what level?
3. Which artifacts does it model: isotopes, adducts, in-source fragments (ISF), label side-products?
4. Which reducing-end labels does it support?

## Released-glycan LC-MS tools (closest to GlyVerity)

| Tool | Reference | Level | Error rate | Artifacts modelled | Notes |
|---|---|---|---|---|---|
| GlycReSoft (2012) | Maxwell et al., PLoS ONE 2012, doi:10.1371/journal.pone.0045474 | MS1, LC-MS | Yes. False positives and FDR estimated with randomized elemental compositions as decoys | Charge states and adducts summarized per composition; input deconvoluted by Decon2LS/DeconTools | Earliest MS1 composition decoy approach found. Must be cited as direct precedent |
| GlycReSoft network smoothing | Klein, Carvalho, Zaia, Bioinformatics 2018, doi:10.1093/bioinformatics/bty397 | MS1, LC-MS | Likelihood scoring with network (biosynthetic) regularization | Isotopic fit, peak shape, mass accuracy, ISF correlation cited from earlier work | Reads mzML/mzXML. Composition network idea overlaps GlyVerity's planned biosynthetic prior |
| GlyQ-IQ | Kronewitter et al., Anal. Chem. 2014, doi:10.1021/ac501492f | MS1 targeted, LC-MS | No FDR found; 99% of assignments passed manual validation | Isotope profiles, glycan family relationships, in-source fragmentation | Human serum native N-glycans |
| MultiGlycan | Yu et al., Bioinformatics 2013, doi:10.1093/bioinformatics/btt190 | MS1 (LC-MS, MALDI) | No FDR found | Overlapping isotope envelopes; ESI adducts | Windows C# |
| MultiGlycan-ESI | Hu et al., Rapid Commun. Mass Spectrom. 2015, doi:10.1002/rcm.7093 | MS1, LC-ESI-MS | No FDR found | Merged adducts and charge states | Permethylated glycans |
| GlycoGenius | Loponte et al., Nat. Commun. 2025, 16:10335, doi:10.1038/s41467-025-65265-2 | MS1 plus MS2 annotation | No FDR, q-value or decoy described in the preprint text (doi:10.1101/2025.03.10.642485). Uses fixed thresholds: isotopic fit 0.8, curve fit 0.5, ppm plus or minus 20, S/N 3 | Isotopes and user-set adducts. ISF not addressed. Label side-products not mentioned | Supports 2-AB, 2-AA, ProA, GirP, permethylation, reduced end. mzML input. Closest active competitor; benchmark against it |
| GlycanDIA Finder | Xie et al., Nat. Commun. 2025, 16:7075, doi:10.1038/s41467-025-61473-y | MS1-centric DIA with MS2 | Yes. Random mass shift applied to theoretical fragment ions, 100 decoy sets, 2% FDR | Isotope peak check; adducts and ISF not mentioned | Native glycans, PGC, Orbitrap. Data MassIVE MSV000093677. Decoys are MS2-level |
| GlycoNote | Anal. Chem. 2023 (described in the GlycanDIA paper as earlier work by the same team) | MS/MS | Target-decoy with iterative decoy searching; random mass shift | Not checked | DOI pending |
| GlyCombo | Kelly and Ashwood, J. Am. Soc. Mass Spectrom. 2024; preprint doi:10.26434/chemrxiv-2024-3j008 | Precursor composition enumeration | No FDR | Multiple adducts; off-by-one isotope errors | Apache-2.0. Labels incl. 2-AB, ProA, RapiFluor-MS, InstantPC. Journal DOI pending |
| GlycoAnnotateR | J. Am. Soc. Mass Spectrom. 2025, doi:10.1021/jasms.5c00093 | De novo composition annotation, MS1 | Reports annotations at an FDR in one use case (MALDI-MSI); method not yet read | Not checked | R package |
| GlycomicsAT | bioRxiv 2025, doi:10.1101/2025.07.02.662857 | MS/MS | Decoys from scrambled monosaccharide masses, total mass kept | Not checked | Transformer-based |

## Adjacent precedents (not released glycans)

| Item | Reference | Why it matters |
|---|---|---|
| FragPipe Match-Between-Glycans | bioRxiv 2026, doi:10.64898/2026.02.18.706650 | MS1-level decoys for glycopeptides: decoy shares RT and IM with target and adds 11 Da; LDA scoring; entrapment check gave 0.6% FDR for implausible glycans. Closest MS1 decoy design to adapt |
| pGlyco | Zeng et al. (PMC4853738) | Spectrum-based glycan decoys for glycopeptides |
| GlycReSoft glycopeptide engine | Klein, Carvalho, Zaia, Nat. Commun. 2024, doi:10.1038/s41467-024-50338-5 | Joint peptide and glycan FDR; glycan network smoothing |
| HUPO HGI first study | Kawahara et al., Nat. Methods 2021, doi:10.1038/s41592-021-01309-x | Community benchmark design, glycoproteomics only |

## General FDR guidance

| Item | Reference | Why it matters |
|---|---|---|
| FDR taxonomy for omics | Burger, Ge, Li, "A unified and practical taxonomy for false discovery rate control in omics research", Nat. Biotechnol. Comment, 13 Nov 2026 (DOI pending) | Groups FDR methods as traditional, empirical-null, or target-decoy/knockoff. GlyVerity's composition FDR is in the target-decoy family, whose key assumption is decoy exchangeability. Cite it to justify the decoy checks in go/no-go condition 3. Not glycomics-specific; builds no tool |

## Libraries GlyVerity can build on

| Library | Reference | Licence | Use |
|---|---|---|---|
| glypy | Klein and Zaia, J. Proteome Res. 2019, doi:10.1021/acs.jproteome.9b00367 | Apache-2.0 | Composition and structure objects; GlyTouCan access |
| glycowork | Thomes, Burkholz, Bojar, Glycobiology 2021, doi:10.1093/glycob/cwab067 | Check | Biosynthetic feasibility priors (later layer) |
| CandyCrunch | Urban et al., Nat. Methods 2024, doi:10.1038/s41592-024-02314-6 | Check | MS/MS structure prediction; topology evidence (later layer) |
| khipu | Li and Zheng, Anal. Chem. 2023 (DOI pending); github.com/shuzhao-li/khipu | Check | Pre-annotation by mass-difference trees; supports derivatization links |

## Not yet checked

GlycoWorkbench, GlycoMod, Skyline glycan workflows, Byos, SimGlycan, LaCyTools/MassyTools,
nQuant, GlyGen and GlyCosmos analysis tools. These go on the Phase 1 task list before Dec 1.

## What this means for the gap

* "Glycomics has no FDR" is false as a blanket claim. Decoy-based estimates exist at MS1
  (GlycReSoft 2012) and MS2 (GlycoNote, GlycanDIA Finder, GlycomicsAT).
* Not found in any tool checked so far: a pre-annotation stage that explains label
  side-products and label-solvent adduct series before assignment, combined with composition
  q-values whose calibration is tested against independent ground truth. This is the defensible
  gap, stated in `go_no_go.md`.
* Absence in our search is not proof of absence. The statement is limited to the tools listed.

## Update 2026-11-23: amino-alditol (+NH3 - O) side product

* Background, verified: PNGase F releases N-glycans as glycosylamines (e.g. US 12,092,644;
  Tarentino et al. cited there). Reductive amination labels such as 2-AB use NaCNBH3.
* Closest precedent found: Figl R, Altmann F. Reductive alkaline release of N-glycans
  generates a variety of unexpected, useful products. Proteomics 2018.
  doi:10.1002/pmic.201700330. Under reductive alkaline release (1 M NaBH4), about one third of
  N-glycans appeared as 1-amino-1-deoxy-glycitols, and glycosylamines were seen when acidic
  conditions were avoided.
* Not found yet: a report of 1-amino-1-deoxy-glycitols formed during PNGase F release
  followed by 2-AB reductive amination (glycosylamine reduced by NaCNBH3 before hydrolysis).
  Quick search only; search further before any novelty claim.

## 2026-12-04: offset discovery and RFMS amine adducts (web search, three queries)

Found (overlap with GlyVerity's offset discovery):
* Discovery of unknown adducts from m/z differences among co-varying ions in metabolomics:
  mzAdan (Anal Bioanal Chem, doi:10.1007/s00216-020-03019-3; found Ca adducts).
* Target-decoy FDR for discovered adducts already exists: "Discovering Matrix Adducts for
  Enhanced Metabolite Profiling with Stable Isotope-Labeled MALDI-MSI" (bioRxiv
  10.1101/2023.06.28.546946) estimates FDR with a decoy matrix and a decoy distribution of m/z
  shifts. NetID (bioRxiv 10.1101/2021.01.06.425569) uses target-decoy FDR for global
  annotation. METASPACE uses decoy adducts for FDR-controlled annotation.
* RFMS and amines: Waters patent US11035832B2 (ESI of glycans with amphipathic, strongly basic
  labels, i.e. RFMS) uses volatile amines (ammonia, diethylamine, triethylamine) in solution.
  Waters best-practice white paper lists metal and formate adducts of RFMS glycans; no amine
  adducts seen there.

Not found: amine adducts (+C2H7N, +C4H11N) of RFMS-labelled glycans reported as ions in released
glycan LC-MS; a time-shift (co-elution) decoy for offset discovery in LC-MS; a demonstration,
against fluorescence, that summing such discovered ions into glycan quantity worsens it.

Consequence: "FDR-controlled adduct discovery" is not novel by itself. Candidate novel points:
(1) co-elution time-shift decoys for LC-MS offset discovery; (2) the quantitative test against
FLD showing discovered ion forms should be reported, not summed; (3) the RFMS amine adduct
series, if a fuller search confirms it is unreported.

## 2026-12-04 (b): fuller novelty search (offset discovery, RFMS amine ions)

Read in full (publisher text via fetch, or package manual):
* GlobalStd / paired mass distance (PMD): Yu M, Olkowicz M, Pawliszyn J. Anal. Chim. Acta 2019,
  doi:10.1016/j.aca.2018.10.062. Read in full (accepted manuscript, UWSpace). Method: RT
  hierarchical clustering (cutoff 10 s), then paired mass distances within each RT group; a PMD
  is kept if it appears in at least a set number of RT groups (10 in the paper; a user parameter).
  No decoy, permutation or error rate. Reported unknown PMDs include 45.06 Da (C2H7N) and
  66.01 Da, in fish in vivo SPME extracts (PFP column, 0.1% formic acid, Waters Xevo G2-S QTof);
  median intensity correlation of kept pairs 0.88. Validation by PCA and an F test among
  replicates, not against an independent quantity. Cites Mahieu and Patti 2017 for revealing
  unknown adducts by frequent-relationship analysis.
* Mahieu NG, Patti GJ. Anal. Chem. 2017, doi:10.1021/acs.analchem.7b02380 (not read in full).
  Earlier data-driven discovery of unknown adducts/background PMDs (e.g. 23.0760 Da, per Yu 2019).
* Follow-up: Yu M, Petrick L. Commun. Chem. 2020, doi:10.1038/s42004-020-00403-z (correction
  published, doi:10.1038/s42004-021-00479-1; not read in full).
* PeakDecoder: Bilbao A et al. Nat. Commun. 2023, doi:10.1038/s41467-023-37031-9. Decoys swap
  40-60% of fragment m/z values between targets at least 3 min apart; precursor, RT and CCS
  are kept. No RT-shifted decoys; no offset discovery.
* Waters patent US11035832B2 (RFMS-type labels): amines (ammonia, diethylamine,
  triethylamine) named as volatile solution components; in-source fragments reported only as
  glycan residue losses; no amine adduct ions and no +45 or +73 Da offsets.

Abstract only (not read in full; not relied on):
* ISFrag, Guo et al. Anal. Chem. 2021, doi:10.1021/acs.analchem.1c01644: de novo ISF
  recognition from co-elution and MS2.
* Ma, Gandhi, Reilly, Molecules 2021, doi:10.3390/molecules26216481: aldehyde impurities in
  trialkylamines form Schiff-base adducts on peptides (+26 Da shown). Different masses from ours.

Consequence for novelty (replaces the 2026-12-04 list above where they differ):
* Data-driven discovery of unexpected mass offsets among co-eluting LC-MS ions is NOT novel
  (Mahieu and Patti 2017; GlobalStd 2019; mzAdan 2020). Do not claim it.
* Still not found: an error rate for each discovered offset from a time-shift (co-elution)
  null. GlobalStd uses a fixed count of RT groups; PeakDecoder shifts fragment m/z, not time.
  Claim only this, and cite Mahieu and Patti and GlobalStd as the closest precedents.
* +C2H7N (45.058): NOT a candidate novel RFMS finding. GlobalStd reported the same PMD (45.06,
  C2H7N) as an unknown adduct in fish extracts with no glycan label. In our runs it was learned
  only in GPST000705 (IgG ctr 20 parents; Ring14), not in the other RFMS lab (PXD078897). ProA
  learned +45.0547/+45.0544, 3 mDa from C2H7N, so possibly a different species. Treat +C2H7N as
  a system or lab background adduct unless shown otherwise.
  MS2 (DEVLOG 2026-12-04 (19)): the +C2H7N ions of four IgG glycans give the protonated glycan
  [M+2H]2+ as a product in 126 of 148 spectra (two runs), consistent with a loosely bound amine
  adduct. +C4H11N: no MS2 acquired.
* +C4H11N (73.089, the only CHNO formula within 1.5 mDa): no report found. Seen only in
  GPST000705 (4 and 7 parents). Hypothesis, not tested: diethylamine, matching the
  2-(diethylamino)ethyl group of RFMS. Test before any claim: MS2 of the adduct ion (neutral loss
  of 73.089 to the protonated glycan). One lab only, so at most a case report.
* GPST000705 methods checked (Messina et al., Biomolecules 2026, doi:10.3390/biom16060760, read in
  full): mobile phase A 200 mM ammonium formate pH 4.4 (Waters glycan solution), B acetonitrile;
  no amine additive named. Other amine named in the workflow: Tris-HCl (1 M, pH 9) to neutralise
  the Protein G eluate, before glycan release (Tris is C4H11NO3, not C4H11N). So the stated
  solvents do not explain +C4H11N or +C2H7N. The paper describes no MS2 acquisition settings,
  though it mentions ESI MS/MS in the results.
* Still not found: an FLD test showing that discovered ion forms should be reported, not
  summed.
