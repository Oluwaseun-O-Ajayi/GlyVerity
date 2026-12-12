# GlyVerity

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25120040.svg)](https://doi.org/10.5281/zenodo.25120040)

**Artifact-aware, FDR-controlled glycan composition assignment for released-glycan LC-MS.**

Released-glycan LC-MS profiles are usually reported without an error rate, and many detected
features are isotopes, adducts, label side-products or in-source fragments of other glycans
rather than distinct glycans. GlyVerity groups the ions that belong to one glycan, assigns
compositions with target-decoy q-values, and says for each run whether its decoys describe its
chance matches.

- **Clean:** groups features into species (charge states, Na+/K+/NH4+/Ca2+ adduct ions,
  isotope readings, label side-products, in-source fragments, dimers); every relation family is
  calibrated against decoy relations, and recurring unknown mass offsets are learned from the
  run itself against a time-shifted null.
- **Assign:** composition and reducing-end matching on recalibrated masses, with q-values from
  odd-hydrogen decoy libraries, and a per-run exchangeability check (are there more near-misses
  at 15-30 and 30-50 ppm than the decoys predict?).
- **Report:** a feature table with species, ion form, matches and q-values, a run summary, an
  optional comparison with the fluorescence trace of the same injection, and a target table for
  [GlyVAS](https://doi.org/10.5281/zenodo.21652568) quantitation. Structural specificity with
  GlyTouCan identifiers and MIRAGE-ready output are planned for v1.0.

## Status

Version 0.1 (December 2026). Tested on labelled released N-glycans (2-AB, procainamide,
RapiFluor-MS) from public data and on the author's data; see [Validation](#validation) and the
dated record in [DEVLOG.md](DEVLOG.md). Not yet a validated replacement for vendor or regulated
software.

## Install

Python 3.10 or later.

```bash
git clone https://github.com/Oluwaseun-O-Ajayi/GlyVerity.git
cd GlyVerity
python -m pip install -e ".[ms,dev]"       # add ",agilent" to read Agilent .d folders
pytest -q
```

## Use

```bash
glyverity RUN.mzML OUT_DIR --label RFMS --window 8 40
glyverity RUN.mzML OUT_DIR --label 2-AB --window 15 50 --fld-csv RUN_UV1.csv --lag auto
glyverity RUN.d    OUT_DIR --label 2-AB --window 15 50 --lag auto      # Agilent .d with FLD
glyverity --help
```

`--label` is the reducing-end label (2-AB, ProA, RFMS) and `--window` the retention-time window
in minutes; set it from where the glycans elute (for example from the fluorescence trace) so
the injection front and the column wash are left out. `--noise` is the MS1 intensity below
which mass traces are not started (default 100); keep it below the instrument's background level.

Options most runs need only when the data call for them:

| Option | Default | Use |
|---|---|---|
| `--fld-csv FILE`, `--fld-column` | none | fluorescence trace (CSV from `tools/thermo_channels`) for alignment and validation |
| `--lag auto` | 0 | estimate the FLD-to-MS delay from the trace and the glycan ion current |
| `--carriers` | Na,K,NH4,Ca | cations allowed in adduct relations (Ca alone, never in a mixture) |
| `--adduct-direction` | mass | for one Na, K or Ca the lighter, protonated reading is the glycan even when the adduct ion is stronger |
| `--offsets` | report | learned ion forms are grouped with their glycan but left out of its quantity (`absorb` adds them) |
| `--mass-offset-search PPM` | 0 (off) | find and correct a global m/z scale error larger than `--ppm` from target vs decoy matches |
| `--grid` | auto | sum and centroid spectra stacked from ion-mobility slices on one m/z grid |
| `--trace-ppm` | = `--ppm` | tolerance for linking centroids across scans, for instruments with large scan-to-scan scatter |
| `--mzml` | off | also write the MS1 window as mzML |

## Outputs

Each run writes to `OUT_DIR`:

| File | Content |
|---|---|
| `census_features.tsv` | one row per feature: m/z, charge, retention time, intensity, species, ion form (H, 1Na, 1Ca, isf:..., learned:...), class, composition matches with end group and flags, species error (ppm), species q-value, run status |
| `census_run.tsv` | version, settings, feature and species counts, confident species, target and decoy counts with Poisson P in the 15-30 and 30-50 ppm bands, and the run status (`exchangeable` or `target excess in ...`) |
| `glyvas_targets.csv` | confident labelled glycans (q <= 0.05, one unflagged reading with the run's label) as `name, mz, glycan, rt_min, rt_max` for `lcms-batch --targets` in GlyVAS |
| `fld_validation.tsv` | with `--fld-csv` or an Agilent FLD channel: FLD peaks, the glycans in each, MS and FLD shares |

The log (standard output) adds the decoy calibration of every relation family, learned offsets
with their time-shift null, the mass recalibration, the strongest assigned and unassigned
species, and the FLD comparison.

**Reading the run status.** q-values assume that decoy matches behave like the run's chance
target matches. When target matches at 15-30 or 30-50 ppm outnumber decoy matches (Poisson
P < 0.01), the run holds near-misses the decoys do not model, typically real ions of forms not
yet in the relation list. The q-values of such a run are reported, and the status says so.

## Validation

FLD-paired runs (the fluorescence trace of the same injection is the reference profile):
21 runs from 4 public datasets (zenodo.4705546 bovine fetuin 2-AB; PXD077477 interferon-beta
2-AB and procainamide; GPST000705 IgG RapiFluor-MS; PXD078897 aflibercept RapiFluor-MS with
five mobile-phase additives in triplicate). Per-run numbers, logs and the scripts that produce
them are in `data/results/` and [DEVLOG.md](DEVLOG.md) (six-run set: 2026-12-03; DD033 and the current defaults: entries 35-39).

Known limits of v0.1:

- Composition space: Hex 3-9, HexNAc 2-6, dHex 0-1, NeuAc 0-4, NeuGc 0-1; larger multi-antennary
  glycans (HexNAc 7 and above) are not searched.
- Labelled, released N-glycans only; permethylated, reduced and native glycans are not supported.
- mzML files built from stacked ion-mobility profile slices with large day-to-day m/z errors
  (MOBILion SLIM data converted through Agilent .d) did not yield trustworthy assignments
  (DEVLOG entries 40-49).

## Related software

GlyVerity extends LC-MS Data Processor, renamed GlyVAS from version 2.0.0
([doi:10.5281/zenodo.21652568](https://doi.org/10.5281/zenodo.21652568)), which quantifies
glycan targets from mzML over a grid of processing settings and compares the result with the
fluorescence trace. GlyVerity decides which ions belong to which glycan and which compositions
pass the error rate; `glyvas_targets.csv` hands those glycans to GlyVAS.

GlyVerity builds on [pyOpenMS](https://pyopenms.readthedocs.io) for mzML input and feature
finding.

## Documentation

* [Architecture](docs/architecture.md)
* [Phase 1: prior art](docs/phase1/prior_art.md)
* [Phase 1: claim verification](docs/phase1/claims_verification.md)
* [Phase 1: go/no-go](docs/phase1/go_no_go.md)
* [Dataset catalog](data/catalog/README.md)
* [Development log](DEVLOG.md)

## Citation

Ajayi, O. O. GlyVerity: artifact-aware, FDR-controlled glycan composition assignment for
released-glycan LC-MS, version 0.1.0. Zenodo, 2026.
[doi:10.5281/zenodo.25120041](https://doi.org/10.5281/zenodo.25120041)

To cite every version, use [doi:10.5281/zenodo.25120040](https://doi.org/10.5281/zenodo.25120040),
which always resolves to the latest release. `CITATION.cff` gives the same record.

## Author

Oluwaseun O. Ajayi, Department of Chemistry, University of Georgia
ORCID: [0000-0003-0040-7217](https://orcid.org/0000-0003-0040-7217)

## License

MIT
