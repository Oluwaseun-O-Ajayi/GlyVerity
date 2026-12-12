# Changelog

## 0.1.0 (2026-12-12)

First release.

* `glyverity` command for one LC-MS run (mzML, or Agilent .d with its FLD channel): MS1 feature
  finding, species grouping with decoy-calibrated relation families (charge states, Na+, K+,
  NH4+ and Ca2+ adduct ions, isotope readings, label side-products, in-source fragments,
  dimers), recurring offsets learned against a time-shifted null, mass recalibration, and
  composition assignment with odd-hydrogen decoy q-values.
* Per-run exchangeability check in the 15-30 and 30-50 ppm bands, reported as the run status.
* Outputs: census_features.tsv, census_run.tsv, glyvas_targets.csv (input for GlyVAS
  `lcms-batch --targets`), and fld_validation.tsv when a fluorescence trace is given.
* Defaults: carriers Na, K, NH4, Ca (Ca alone); adduct direction by mass for one Na, K or Ca.
* Options for difficult data: global m/z offset search, ion-mobility grid collapse, separate
  trace tolerance.
* Tested on 21 FLD-paired runs from four public datasets (2-AB, procainamide, RapiFluor-MS).
