"""Feature-first census of one LC-MS run (mzML or Agilent .d): features, species, assignments.

Steps
  1. MS1 scans in the window go into an OpenMS experiment (optionally written as mzML).
  2. OpenMS FeatureFindingMetabo finds isotope-envelope features.
  3. Features are grouped into species (charge states, Na+/K+/NH4+ adduct ions).
  4. Species are matched to compositions x reducing-end groups.
  5. Layers run on the matches: adduct/isotope isobars, in-source fragments, side-product series.
  6. Every feature's intensity is assigned to one class; shares are printed.

Usage
-----
    glyverity RUN.mzML|RUN.d OUT_DIR --label 2-AB --window 15 50 [--noise 100] [--mzml]
    (python scripts/census_run.py ... is the same command)
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

from glyverity import __version__
from glyverity import annotate as an
from glyverity import chemistry as ch
from glyverity.align import estimate_lag, targeted_ion_current
from glyverity.annotate import composition_string
from glyverity.census import (
    CLASSES,
    FAMILIES,
    absorption_stats,
    assign_species,
    classify,
    family_cutoffs,
    group_species,
    known_offsets,
    reclassify_oxonium,
    repair_charges,
    resolve_by_label_support,
    target_nominal,
    target_table,
    unassigned_report,
)
from glyverity.discover import discover_offsets
from glyverity.export import band_status, glyvas_targets
from glyverity.fdr import (
    PENT_RESIDUE,
    best_errors,
    decoy_libraries,
    entrapment_check,
    entrapment_library,
    estimate_mass_offset,
    exchangeability,
    exchangeability_without_families,
    grouped_qvalues,
    lattice_decoy_libraries,
    odd_h_shifts,
    qvalues,
    recalibrate,
    signed_errors,
)
from glyverity.features import (
    find_features,
    load_mzml_ms1,
    scans_from_centroid,
    to_msexperiment,
    write_mzml,
)
from glyverity.io_agilent import fld_traces, ms1_mask, scan_records
from glyverity.io_traces import read_trace_csv
from glyverity.layers import AdductIsotopeIsobar, InSourceFragment, LabelSideProductSeries
from glyverity.validate import (
    bootstrap_tv_difference,
    log_ratio_slope,
    permutation_test,
    shares,
    total_variation,
    windows_for,
)

TAG_C3H9N = ch.formula_mass({"C": 3, "H": 9, "N": 1}) - ch.ATOMIC_MASS["O"]
LATTICE_SHIFTS = (3, 5, 7, 9, -3, -5, -7, -9)
NH3_RA = ch.formula_mass({"N": 1, "H": 3}) - ch.ATOMIC_MASS["O"]  # amino-alditol (hypothesis)
SEARCH = {"Hex": (3, 9), "HexNAc": (2, 6), "dHex": (0, 1), "NeuAc": (0, 4), "NeuGc": (0, 1)}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="glyverity", description=__doc__.splitlines()[0])
    ap.add_argument("--version", action="version", version=f"glyverity {__version__}")
    ap.add_argument("run", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--label", default="2-AB", choices=["2-AB", "ProA", "RFMS"])
    ap.add_argument("--window", nargs=2, type=float, default=(15.0, 50.0))
    ap.add_argument("--ppm", type=float, default=10.0)
    ap.add_argument("--noise", type=float, default=100.0)
    ap.add_argument("--lag", default="0",
                    help="MS minus FLD time (min), or 'auto' to estimate it from FLD and MS TIC")
    ap.add_argument("--fld-csv", type=Path, default=None,
                    help="FLD trace as CSV (time_min, signal), e.g. from tools/thermo_channels")
    ap.add_argument("--fld-column", default=None, help="signal column in --fld-csv")
    ap.add_argument("--decoys", choices=("oddH", "lattice"), default="oddH",
                    help="composition decoys: odd-hydrogen shifts (default) or shifts that keep "
                         "each target's mass defect per dalton")
    ap.add_argument("--oacetyl", action="store_true",
                    help="also search O-acetyl forms of sialylated compositions (1 or 2 O-acetyl "
                         "groups, C2H2O each, on compositions with NeuAc)")
    ap.add_argument("--fdr-groups", choices=("on", "off"), default="on",
                    help="with --oacetyl: separate composition FDR for base and O-acetyl "
                         "compositions (on), or one FDR over the joint space (off)")
    ap.add_argument("--entrapment", choices=("off", "pent"), default="off",
                    help="entrapment test of the q-values: search every composition plus one "
                         "pentose (absent from mammalian N-glycans) alongside the targets and "
                         "report the estimated false discovery proportion; validation only, "
                         "the ordinary results are unchanged")
    ap.add_argument("--offset-rounds", type=int, default=2,
                    help="rounds of offset discovery: round 1 runs on the first grouping; each "
                         "further round runs on the decoy-calibrated grouping (where chance "
                         "adduct-mixture readings are released) and, if it learns new offsets, "
                         "repeats the calibration (default 2)")
    ap.add_argument("--offset-diag", action="store_true",
                    help="diagnostic: also run offset discovery on charge-state species only "
                         "(no pass-2 absorption) and show, for each candidate found only there, "
                         "how the first grouping had read the candidate ion")
    ap.add_argument("--offsets", choices=("report", "absorb", "off"), default="report",
                    help="offsets recurring between co-eluting glycans, found with time-shift "
                         "decoys: 'report' groups their ions with the glycan (decoy-calibrated "
                         "family) but leaves them out of its quantity (default); 'absorb' also "
                         "counts them in quantity; 'off' skips discovery")
    ap.add_argument("--merge-adducts", action="store_true",
                    help="one decoy-calibrated adduct family (single cations and mixtures), as "
                         "before 2026-12-04; default splits them")
    ap.add_argument("--carriers", default="Na,K,NH4,Ca",
                    type=lambda v: tuple(x for x in v.split(",") if x),
                    help="cations that may replace H+ in adduct relations (Ca alone only; add "
                         "C2H8N for dimethyl/ethylammonium; Na,K,NH4 for the behaviour before "
                         "2026-12-10)")
    ap.add_argument("--trace-ppm", type=float, default=0.0,
                    help="tolerance for linking a centroid across scans into a mass trace "
                         "(feature finding only); 0 = same as --ppm. For instruments whose "
                         "centroids scatter more than --ppm from scan to scan")
    ap.add_argument("--mass-offset-search", type=float, default=0.0, metavar="PPM",
                    help="search +/- PPM for a global m/z scale error (target vs odd-H decoy "
                         "matches) and correct the features before grouping; 0 = off")
    ap.add_argument("--grid", choices=("auto", "on", "off"), default="auto",
                    help="mzML spectra stacked from ion-mobility slices on one m/z grid (repeated "
                         "m/z values): sum and centroid them ('auto' when the median share of "
                         "repeated values exceeds 0.2)")
    ap.add_argument("--grid-merge-ppm", type=float, default=20.0,
                    help="after centroiding stacked grid spectra, merge centroids closer than this")
    ap.add_argument("--adduct-direction", choices=("intensity", "mass"), default="mass",
                    help="which species of an adduct pair is the molecule: 'mass' (default: "
                         "for one Na, K or Ca the lighter, protonated reading even when the "
                         "adduct ion is stronger) or 'intensity' (always the stronger, as before "
                         "2026-12-10)")
    ap.add_argument("--rt-tol", type=float, default=0.25, help="co-elution tolerance (min)")
    ap.add_argument("--max-shift", type=float, default=6.0,
                    help="largest retention shift between a label and a side-product form (min)")
    ap.add_argument("--mzml", action="store_true", help="also write the MS1 window as mzML")
    ap.add_argument("--decoy-shifts", default="0.23,0.41,0.59,0.77",
                    help="comma-separated Da shifts for decoy grouping runs ('' to skip)")
    ap.add_argument("--relation-fdr", type=float, default=0.05,
                    help="largest chance share allowed per relation family")
    ap.add_argument("--series-detail", action="store_true",
                    help="print every label/side-product pair with its fluorescence values")
    args = ap.parse_args(argv)
    print(f"glyverity {__version__}")
    sys.stdout.reconfigure(line_buffering=True)  # lines appear as they are printed, even in a pipe
    t0 = time.time()

    def stage(msg: str) -> None:
        print(f"[{time.time() - t0:7.0f} s] {msg}", file=sys.stderr, flush=True)

    args.out.mkdir(parents=True, exist_ok=True)
    lo, hi = args.window
    if args.run.suffix.lower() == ".mzml":  # converted vendor file (e.g. Thermo .raw); no FLD
        files = []
        grid_rep: dict = {}
        exp = load_mzml_ms1(str(args.run), lo, hi, grid_mode=args.grid, merge_ppm=args.grid_merge_ppm,
                            report=grid_rep)
        print(f"mzML spectra: median share of repeated m/z values {grid_rep['duplicate_share']:.2f}; "
              + ("stacked grid slices summed and centroided (PeakPickerHiRes, centroids within "
                 f"{args.grid_merge_ppm:g} ppm merged)" if grid_rep["grid_collapsed"] else "used as stored"))
    else:
        import rainbow

        files = list(rainbow.read(str(args.run), centroid=True).datafiles)
        ms = next(df for df in files if str(df.detector) == "MS" and hasattr(df, "scan"))
        keep = ms1_mask(scan_records(os.path.join(str(args.run), "AcqData")))
        exp = to_msexperiment(list(scans_from_centroid(ms, keep, lo, hi)))
    if args.mzml:
        path = args.out / "ms1_window.mzML"
        write_mzml(exp, str(path))
        print(f"mzML: {path}")

    stage(f"loaded {exp.getNrSpectra()} MS1 scans")
    trace_ppm = args.trace_ppm if args.trace_ppm > 0 else args.ppm
    feats = find_features(exp, ppm=trace_ppm, noise=args.noise)
    if trace_ppm != args.ppm:
        print(f"mass traces linked across scans within {trace_ppm:g} ppm (matching stays at {args.ppm:g} ppm)")
    stage(f"feature finding done: {len(feats)} features")
    n_raw = len(feats)
    feats, n_fix = repair_charges(feats, ppm=args.ppm)
    groups = {args.label: ch.LABELS[args.label].added_mass, "free": 0.0, "C3H9N-RA": TAG_C3H9N,
              "NH3-RA": NH3_RA}
    comps = [c for c in an.enumerate_compositions(SEARCH)
             if c.get("HexNAc", 0) >= 2 and c.get("Hex", 0) >= 3
             and c.get("NeuAc", 0) + c.get("NeuGc", 0) <= c["HexNAc"] - 1]
    if args.oacetyl:
        comps += [dict(c, OAc=k) for c in comps if c.get("NeuAc", 0) >= 1 for k in (1, 2)]
        print(f"O-acetyl forms searched: {sum(1 for c in comps if c.get('OAc'))} compositions "
              f"(1 or 2 O-acetyl on NeuAc-containing compositions)")
    if args.mass_offset_search > 0:
        # a global m/z scale error larger than the search tolerance, found from where target
        # compositions outnumber odd-H decoys among features with two or more isotopes
        tm = np.array([m for m, _, _ in target_table(comps, groups)])
        dl, _ = decoy_libraries(tm, odd_h_shifts(), ppm=args.ppm)
        use = [f for f in feats if f.n_isotopes >= 2]
        mo = estimate_mass_offset(np.array([f.neutral_mass for f in use]), tm, dl,
                                  window_ppm=args.mass_offset_search)
        print(f"mass offset search +/-{args.mass_offset_search:g} ppm on {len(use)} features: best "
              f"window centre {mo['centre_ppm']:+.0f} ppm, target {mo['n_target']} vs decoy mean "
              f"{mo['decoy_mean']:.1f} (largest decoy-vs-decoy excess {mo['null_max_excess']:.1f}; "
              f"adjusted p {mo['p_adjusted']:.2g}) -> "
              + (f"m/z corrected by {-mo['offset_ppm']:+.1f} ppm" if mo["accepted"] else "no correction"))
        if mo["accepted"]:
            k = 1.0 + mo["offset_ppm"] * 1e-6
            feats = [replace(f, mz=f.mz / k) for f in feats]
    rec: list = []
    learned: list[tuple[str, float]] = []
    species = group_species(feats, ppm=args.ppm, rt_tol=args.rt_tol, carriers=args.carriers, adduct_by_mass=args.adduct_direction == "mass", extra_relations=learned, record=rec)
    if args.offsets != "off":
        # parents must match a glycan composition within args.ppm (before recalibration), so
        # ladders of background ions are not learned as glycan ion forms
        lib = np.sort([m for m, _, _ in target_table(comps, groups)])
        smass0 = np.array([s.neutral_mass for s in species])
        ii = np.clip(np.searchsorted(lib, smass0), 1, lib.size - 1)
        near = np.minimum(np.abs(smass0 - lib[ii - 1]), np.abs(smass0 - lib[ii]))
        is_glycan = near <= smass0 * args.ppm * 1e-6
        found, info = discover_offsets(smass0, [s.rt for s in species],
                                       [s.intensity for s in species], known_offsets(args.carriers),
                                       parent_ok=is_glycan)
        print(f"  parents limited to {int(is_glycan.sum())} of {len(species)} species within "
              f"{args.ppm:g} ppm of a composition")
        shown = [k for k in info["counts"] if info["threshold"] is None or k <= info["threshold"]]
        print("offset discovery among co-eluting species (time-shift decoys, +/-1-3 min; offsets "
              "recurring on >= k parents): " + ", ".join(
                  f"k>={k}: target {info['counts'][k][0]}, decoy {info['counts'][k][1]:.1f}"
                  for k in shown[:8]) + f"; threshold k = {info['threshold']}")
        if info["threshold"] is None:
            print("  no offset passes 5% chance")
        for o in found:
            ex = "; ".join(f"{m:.4f}@{t:.2f}" for m, t in o.examples)
            print(f"  learned offset {o.delta:+.4f} Da on {o.n_parents} parents (e.g. {ex})")
        print("  strongest candidate offsets (target parents; for checking what was not learned): "
              + ", ".join(f"{d:+.4f} ({n})" for d, n in info["top"]))
        if args.offset_diag:
            sp1 = group_species(feats, ppm=args.ppm, rt_tol=args.rt_tol, carriers=args.carriers, adduct_by_mass=args.adduct_direction == "mass",
                                family_cut={f: 0.0 for f in FAMILIES})
            m1 = np.array([s.neutral_mass for s in sp1])
            j1 = np.clip(np.searchsorted(lib, m1), 1, lib.size - 1)
            ok1 = np.minimum(np.abs(m1 - lib[j1 - 1]), np.abs(m1 - lib[j1])) <= m1 * args.ppm * 1e-6
            _, info1 = discover_offsets(m1, [s.rt for s in sp1], [s.intensity for s in sp1],
                                             known_offsets(args.carriers), parent_ok=ok1)
            print(f"  diagnostic, charge-state species only ({len(sp1)} species, {int(ok1.sum())} "
                  f"parents): threshold k = {info1['threshold']}; candidates: "
                  + ", ".join(f"{d:+.4f} ({n})" for d, n in info1["top"]))
            form_of = {f.feature_id: (s.species_id, form) for s in species for f, form in s.members}
            by_id = {s.species_id: s for s in species}
            seen = [o.delta for o in found]
            for d, n in info1["top"]:
                if n < 2 or any(abs(d - x) <= 0.005 for x in seen):
                    continue
                notes = []
                for i in np.flatnonzero(ok1):
                    hit = [s for s in sp1 if abs(s.neutral_mass - m1[i] - d) <= 0.005
                           and abs(s.rt - sp1[i].rt) <= 0.08]
                    for s in hit:
                        f0 = max((f for f, _ in s.members), key=lambda f: f.intensity)
                        sid, form = form_of[f0.feature_id]
                        host = by_id[sid]
                        notes.append(f"{s.neutral_mass:.4f}@{s.rt:.2f} -> first grouping: "
                                     f"'{form}' of {host.neutral_mass:.4f}")
                print(f"    {d:+.4f} ({n} parents): " + ("; ".join(notes[:4]) or "no ion found"))
        learned = [(f"{o.delta:+.3f}", o.delta) for o in found]
        rec = []
        species = group_species(feats, ppm=args.ppm, rt_tol=args.rt_tol, carriers=args.carriers, adduct_by_mass=args.adduct_direction == "mass", extra_relations=learned, record=rec)
    print(f"{exp.getNrSpectra()} MS1 scans -> {n_raw} features ({n_fix} split envelopes "
          f"re-merged, {len(feats)} after repair) -> {len(species)} species at {args.ppm:g} ppm")
    print(f"adduct carriers: H+ plus {', '.join(args.carriers)}; adduct direction by {args.adduct_direction}")
    total = sum(f.intensity for f in feats)
    shifts = [float(x) for x in args.decoy_shifts.split(",") if x.strip()]

    def calibrate(learned):
        """Decoy-calibrate the relation families with the given learned offsets; returns the
        calibrated species and the cutoffs."""
        rec = []
        species = group_species(feats, ppm=args.ppm, rt_tol=args.rt_tol, carriers=args.carriers, adduct_by_mass=args.adduct_direction == "mass",
                                extra_relations=learned, record=rec)
        tgt = absorption_stats(species)
        # one decoy family at a time, the other families real (same candidate pool as target)
        drecs = [[] for _ in shifts]
        # --merge-adducts restores one adduct family (single cations and mixtures together),
        # as before 2026-12-04, for comparison
        fam_sets = {f: [f] for f in FAMILIES}
        if args.merge_adducts:
            fam_sets = {f: [f] for f in FAMILIES if f != "adduct_multi"}
            fam_sets["adduct"] = ["adduct", "adduct_multi"]
        for fam, members in fam_sets.items():
            stage(f"decoy grouping, family {fam}")
            for i, d in enumerate(shifts):
                r: list = []
                group_species(feats, ppm=args.ppm, rt_tol=args.rt_tol, carriers=args.carriers, adduct_by_mass=args.adduct_direction == "mass", extra_relations=learned, decoy_shift=d,
                              decoy_families=members, record=r)
                drecs[i].extend((fam, v) for f, v in r if f in members)
        stage("decoy calibration of relation families done")
        rec_c = [("adduct" if args.merge_adducts and f == "adduct_multi" else f, v) for f, v in rec]
        cut = family_cutoffs(rec_c, drecs, fdr=args.relation_fdr)
        if args.merge_adducts:
            cut["adduct_multi"] = cut["adduct"]
        print(f"relation families at {args.ppm:g} ppm / {args.rt_tol:g} min (target / decoy mean / "
              f"chance share; decoy shifts one family at a time) and score cutoff for <= "
              f"{args.relation_fdr:.0%} chance (score = max(ppm/{args.ppm:g}, dRT/{args.rt_tol:g})):")
        for fam in fam_sets:
            tn = sum(tgt[f"n:{m}"] for m in fam_sets[fam])
            dm = float(np.mean([sum(1 for f, _ in r if f == fam) for r in drecs]))
            share = f"{dm / tn:6.1%}" if tn else "     -"
            print(f"      {fam:<12} {tn:5d} {dm:7.1f}  {share}   -> {cut[fam]:.3f} "
                  f"({cut[fam] * args.ppm:.1f} ppm, {cut[fam] * args.rt_tol:.3f} min)")
        rec = []
        species = group_species(feats, ppm=args.ppm, rt_tol=args.rt_tol, carriers=args.carriers, adduct_by_mass=args.adduct_direction == "mass", extra_relations=learned, family_cut=cut,
                                record=rec)
        nd_fam = 0.0
        for fam, members in fam_sets.items():
            counts = []
            for d in shifts:
                r = []
                group_species(feats, ppm=args.ppm, rt_tol=args.rt_tol, carriers=args.carriers, adduct_by_mass=args.adduct_direction == "mass", extra_relations=learned, decoy_shift=d,
                              decoy_families=members, family_cut=cut, record=r)
                counts.append(sum(1 for f, _ in r if f in members))
            nd_fam += float(np.mean(counts))
        nt = len(rec)
        tgt = absorption_stats(species)
        print(f"after family tolerances: {len(species)} species; {nt} absorptions "
              f"({100 * tgt['intensity'] / total:.1f}% of intensity), decoy sum over families "
              f"{nd_fam:.1f} -> estimated chance share {nd_fam / max(nt, 1):.1%}")
        return species, cut

    def discover_on(species, known):
        lib = np.sort([m for m, _, _ in target_table(comps, groups)])
        m0 = np.array([s.neutral_mass for s in species])
        ii = np.clip(np.searchsorted(lib, m0), 1, lib.size - 1)
        ok = np.minimum(np.abs(m0 - lib[ii - 1]), np.abs(m0 - lib[ii])) <= m0 * args.ppm * 1e-6
        found, info = discover_offsets(m0, [s.rt for s in species], [s.intensity for s in species],
                                       known, parent_ok=ok)
        return found, info, int(ok.sum())

    if shifts:
        species, cut = calibrate(learned)
        for rnd in range(2, max(args.offset_rounds, 1) + 1):
            if args.offsets == "off":
                break
            known = sorted(set(known_offsets(args.carriers)) | {d for _, d in learned}
                           | {-d for _, d in learned})
            new, info_r, n_par = discover_on(species, known)
            print(f"offset discovery round {rnd} on the calibrated grouping ({len(species)} species, "
                  f"{n_par} parents): threshold k = {info_r['threshold']}; candidates: "
                  + ", ".join(f"{d:+.4f} ({n})" for d, n in info_r["top"][:10]))
            for o in new:
                ex = "; ".join(f"{m:.4f}@{t:.2f}" for m, t in o.examples)
                print(f"  learned offset {o.delta:+.4f} Da on {o.n_parents} parents (e.g. {ex})")
            if not new:
                print("  no new offset; calibration kept")
                break
            learned = learned + [(f"{o.delta:+.3f}", o.delta) for o in new]
            species, cut = calibrate(learned)

    stage("grouping done; assigning compositions")
    asg = assign_species(species, comps, groups, ppm=args.ppm)

    # composition q-values: odd-hydrogen decoys (octet-rule violations), separate search
    tmass = np.array([m for m, _, _ in target_table(comps, groups)])
    if args.decoys == "lattice":
        shift_lab = [f"{k:+d}" for k in LATTICE_SHIFTS]
        nominal = np.array(target_nominal(comps, groups), float)
        libs, removed = lattice_decoy_libraries(tmass, nominal, LATTICE_SHIFTS, ppm=args.ppm)
        decoy_desc = "defect-preserving decoy libraries (+/-3,5,7,9 nominal Da)"
    else:
        shifts_h = odd_h_shifts()
        shift_lab = [f"{d / ch.ATOMIC_MASS['H']:+.0f}H" for d in shifts_h]
        libs, removed = decoy_libraries(tmass, shifts_h, ppm=args.ppm)
        decoy_desc = "odd-H decoy libraries (+/-3,5,7,9 H)"
    smass_raw = np.array([s.neutral_mass for s in species])
    tsort = np.sort(tmass)
    # anchors: species seen in two or more charge states, matching a target within the
    # search tolerance; their charge states confirm the neutral mass independently
    nz = np.array([len({f.charge for f, form in s.members if form == "H"}) for s in species])
    se_raw = signed_errors(smass_raw, tsort)
    anchors = (nz >= 2) & (np.abs(se_raw) <= args.ppm)
    smass, slope, icpt, n_anc = recalibrate(smass_raw, se_raw, anchors)
    se = signed_errors(smass, tsort)
    if n_anc < 5:
        print(f"\nmass recalibration skipped: {n_anc} anchor species (5 needed)")
    else:
        span = np.ptp(smass_raw[anchors]) / 1000.0
        print(f"\nmass recalibration on {n_anc} anchor species spanning {span:.2f} kDa "
              f"(slope fitted only over >= 1 kDa; 2+ charge states, target "
              f"within {args.ppm:g} ppm): offset {icpt:+.2f} ppm at 2 kDa, slope {slope:+.2f} "
              f"ppm/kDa; anchor error median|abs| {np.median(np.abs(se_raw[anchors])):.2f} -> "
              f"{np.median(np.abs(se[anchors])):.2f} ppm")
    if n_anc:
        print("  anchors (neutral mass, rt, charges, signed error raw -> recalibrated ppm):")
        for i in np.flatnonzero(anchors)[np.argsort(smass_raw[anchors])]:
            zs = ",".join(sorted({str(f.charge) for f, form in species[i].members if form == "H"}))
            print(f"    {smass_raw[i]:10.4f} {species[i].rt:7.3f} z={zs:<5} "
                  f"{se_raw[i]:+6.2f} -> {se[i]:+6.2f}")
    for s, m in zip(species, smass):  # composition assignment on recalibrated masses
        s.neutral_mass = float(m)
    asg = assign_species(species, comps, groups, ppm=args.ppm)
    te = np.abs(se)
    des = [best_errors(smass, lib) for lib in libs]
    scale = [len(tmass) / max(len(lib), 1) for lib in libs]
    qv = qvalues(te, des, max_ppm=args.ppm, scale=scale)
    q_raw = qvalues(np.abs(se_raw), [best_errors(smass_raw, lib) for lib in libs],
                    max_ppm=args.ppm, scale=scale)
    grouped = args.oacetyl and args.fdr_groups == "on" and args.decoys != "lattice"
    if grouped:
        base_comps = [c for c in comps if not c.get("OAc")]
        t0 = np.array([m for m, _, _ in target_table(base_comps, groups)])
        t1 = np.array([m for m, _, _ in target_table([c for c in comps if c.get("OAc")], groups)])
        qv, fdr_grp = grouped_qvalues(smass, [t0, t1], shifts_h, args.ppm)
        q_raw, _ = grouped_qvalues(smass_raw, [t0, t1], shifts_h, args.ppm)
        # band checks and run status on the base space, as without the expansion
        libs, removed = decoy_libraries(t0, shifts_h, ppm=args.ppm)
        te0 = best_errors(smass, t0)
        des = [best_errors(smass, lib) for lib in libs]
        scale = [len(t0) / max(len(lib), 1) for lib in libs]
        print(f"\ngrouped composition FDR: base {len(t0)} target masses, O-acetyl {len(t1)}; "
              f"species by nearest group: base {int(np.sum(fdr_grp == 0))}, O-acetyl "
              f"{int(np.sum(fdr_grp == 1))}; q <= 0.05: base "
              f"{int(np.sum((fdr_grp == 0) & (qv <= 0.05)))}, O-acetyl "
              f"{int(np.sum((fdr_grp == 1) & (qv <= 0.05)))}")
    q_of = {s.species_id: (se[i], qv[i]) for i, s in enumerate(species)}
    te_band = te0 if grouped else te
    n_t, n_d, ratio = exchangeability(te_band, des, (15.0, 30.0), scale=scale)
    print(f"\ncomposition FDR: {len(t0) if grouped else len(tmass)} target masses, "
          f"{len(libs)} {decoy_desc}; "
          f"{sum(removed)} decoys within {args.ppm:g} ppm of a target removed")
    print(f"  exchangeability, best error 15-30 ppm: target {n_t}, decoy mean {n_d:.1f}, "
          f"ratio {ratio:.2f} (1 expected; decoy counts scaled for removed decoys)")
    n_t2, n_d2, ratio2 = exchangeability(te_band, des, (30.0, 50.0), scale=scale)
    print(f"  exchangeability, best error 30-50 ppm: target {n_t2}, decoy mean {n_d2:.1f}, "
          f"ratio {ratio2:.2f}")
    run_status, band_p = band_status({"15-30 ppm": (n_t, n_d), "30-50 ppm": (n_t2, n_d2)})
    print(f"  run status: {run_status} (Poisson P 15-30 ppm {band_p['15-30 ppm']:.2g}, "
          f"30-50 ppm {band_p['30-50 ppm']:.2g}; q-values assume exchangeable decoys)")
    ent = None
    if args.entrapment == "pent":
        elib, n_drop = entrapment_library(tmass, ppm=args.ppm)
        if grouped:
            e0, _ = entrapment_library(t0, ppm=args.ppm)
            e0 = e0[best_errors(e0, tmass) > 2 * args.ppm]  # no O-acetyl glycan as entrapment
            e1 = elib[best_errors(elib, e0) > 1e-3]
            ent = entrapment_check(smass, t0, e0, odd_h_shifts(), ppm=args.ppm,
                                   expansion=(t1, e1))
        else:
            ent = entrapment_check(smass, tmass, elib, odd_h_shifts(), ppm=args.ppm)
        print(f"  entrapment (target + one pentose; {ent['n_entrapment_masses']} masses, {n_drop} "
              f"dropped within {2 * args.ppm:g} ppm of a target): effective ratio r "
              f"{ent['r_eff']:.2f} (chance matches of odd-H shifted species: entrapment "
              f"{ent['r_chance_entrapment']}, target {ent['r_chance_target']}; size ratio "
              f"{ent['r_size']:.2f})")
        for a, v in ent["alpha"].items():
            print(f"    q <= {a:g}: target {v['n_target']}, entrapment {v['n_entrapment']}; "
                  f"estimated FDP combined {v['fdp_combined']:.3f}, lower bound "
                  f"{v['fdp_lower']:.3f}")
        write_entrapment_hits(args.out / "entrapment_hits.tsv", species, smass, ent,
                              target_table(comps, groups), elib, args.ppm)
    band_free = te > 15.0
    per_lib = [k * int(np.sum(band_free & (d > 15.0) & (d <= 30.0))) for k, d in zip(scale, des)]
    print("  decoy band matches by library (scaled): " + ", ".join(
        f"{lab} {n:.1f}" for lab, n in zip(shift_lab, per_lib)))
    n_tf, n_df, ratio_f, rm_t, rm_d = exchangeability_without_families(
        smass, se, [signed_errors(smass, lib) for lib in libs], (15.0, 30.0), scale=scale)
    print(f"  without systematic families (>= 3 band matches one residue apart, signed errors "
          f"within 2 ppm; removed: target {rm_t}, decoy mean {rm_d:.1f}): target {n_tf}, "
          f"decoy mean {n_df:.1f}, ratio {ratio_f:.2f}")
    tsorted = sorted(target_table(comps, groups), key=lambda r: r[0])
    tm = np.array([r[0] for r in tsorted])
    band = [i for i in np.argsort(-np.array([s.intensity for s in species]))
            if 15.0 < te[i] <= 30.0]
    if band:
        print("  target matches in the 15-30 ppm band (strongest first):")
        for i in band[:12]:
            s = species[i]
            j = int(np.argmin(np.abs(tm - smass[i])))
            m, iso, grp = tsorted[j]
            zs = ",".join(sorted({str(f.charge) for f, form in s.members if form == "H"}))
            nm = composition_string(iso[0])
            print(f"    {smass[i]:10.4f} {s.rt:7.3f} min z={zs:<5} {s.intensity:10.0f} "
                  f"{(smass[i] - m) / m * 1e6:+6.1f} ppm  {nm}({grp})")
    top = [i for i in np.argsort(-np.array([s.intensity for s in species])) if te[i] <= args.ppm]
    print("  strongest target-matched species: signed error raw -> recalibrated, q")
    for i in top[:12]:
        s = species[i]
        j = int(np.argmin(np.abs(tm - smass[i])))
        print(f"    {smass_raw[i]:10.4f} {s.rt:7.3f} min z={nz[i]} {s.intensity:10.0f} "
              f"{se_raw[i]:+6.1f} -> {se[i]:+6.1f} ppm  q={qv[i]:.3f}  "
              f"{composition_string(tsorted[j][1][0])}({tsorted[j][2]})")
    sp_int = np.array([s.intensity for s in species])
    tot_int = sum(f.intensity for f in feats)
    for label, mask in (("target match", te <= args.ppm), ("q <= 0.05 (raw)", q_raw <= 0.05),
                        ("q <= 0.05", qv <= 0.05), ("q <= 0.01", qv <= 0.01)):
        print(f"  species with {label:<15}: {int(mask.sum()):4d} of {len(species)}, "
              f"{100 * sp_int[mask].sum() / tot_int:5.1f}% of feature intensity")
    cands = [c for a in asg for c in a.matches]
    by_key = {c.key: c for c in cands}
    fl = [read_trace_csv(args.fld_csv, args.fld_column)] if args.fld_csv else fld_traces(files)
    if args.lag == "auto":
        if not fl:
            raise SystemExit("--lag auto needs an FLD trace")
        spectra = [(s.getRT() / 60.0, *s.get_peaks()) for s in exp.getSpectra()]
        tic_t = np.array([x[0] for x in spectra])
        tic_y = np.array([float(np.sum(x[2])) for x in spectra])
        tmz = [(ch.composition_mass(c) + ch.WATER + ch.LABELS[args.label].added_mass + z * ch.PROTON_MASS) / z
               for c in comps for z in (1, 2, 3)]
        gt, gy = targeted_ion_current(spectra, np.array(tmz), ppm=args.ppm)
        fx, fy = np.asarray(fl[0].times), np.asarray(fl[0].values)
        _, r_tic = estimate_lag(fx, fy, tic_t, tic_y, window=tuple(args.window), max_lag=2.0)
        lag, r = estimate_lag(fx, fy, gt, gy, window=tuple(args.window), max_lag=2.0)
        print(f"FLD-to-MS lag estimated: {lag:+.3f} min (Pearson r {r:.3f} with the {args.label} "
              f"glycan ion current; r with MS1 TIC {r_tic:.3f})")
        args.lag = float(lag)
    else:
        args.lag = float(args.lag)
    if fl:
        for c in cands:
            c.fld_at_apex = float(np.interp(c.apex_time - args.lag, fl[0].times, fl[0].values))

    for e in AdductIsotopeIsobar(ppm=args.ppm, rt_tol=args.rt_tol).evaluate(cands):
        by_key[e.feature_id].flags.append(f"isobar:{e.detail['relation']} of {e.detail['by']}")
    for e in InSourceFragment(ppm=args.ppm, rt_tol=args.rt_tol).evaluate(cands):
        by_key[e.feature_id].flags.append(f"isf:-{e.detail['loss']} of {e.detail['by']}")
    for test in [g for g in groups if g != args.label]:
        trace = (np.asarray(fl[0].times) + args.lag, np.asarray(fl[0].values)) if fl else None
        layer = LabelSideProductSeries(args.label, test, max_shift=args.max_shift,
                                       fld_trace=trace)
        ev = layer.evaluate([c for c in cands if not c.flags])
        s = layer.summary
        fl_txt = (f"fluorescence fraction {s.fluorescence_fraction:.2f} "
              f"({s.n_fluorescence_pairs} clear pairs)" if s.n_fluorescence_pairs
              else "fluorescence untested")
        print(f"series {test} vs {args.label}: n={s.n}, ratio {s.ratio_median:.3f}, "
              f"spread {s.ratio_spread:.3f}, shift {s.rt_shift_median:+.2f} min, {fl_txt} -> "
              f"{'SERIES' if s.is_series else 'not a series'}")
        if args.series_detail and layer.pairs:
            print(f"    FLD peaks detected: {layer.n_fld_peaks}; tail shape "
                  f"{'measured' if layer.profile else 'not measurable (no isolated peaks), fixed clearance used'}")
            if layer.profile:
                sides = ", ".join(f"{'trailing' if k > 0 else 'leading'} from {v[2]} peaks"
                                  for k, v in sorted(layer.profile.items()))
                print(f"    tail correction: {layer.n_fld_peaks} FLD peaks; shape {sides}")
            print("    composition                     ref_rt  test_rt  ratio   FLD_ref  "
                  "FLD_test  FLD_expected  FLD_tail  used")
            for r in layer.pairs:
                print(f"    {r['name']:<30} {r['ref_rt']:7.3f} {r['test_rt']:8.3f} {r['ratio']:6.3f} "
                      f"{r['fld_ref']:9.3g} {r['fld_test']:9.3g} {r['fld_expected']:13.3g} "
                      f"{r['fld_tail']:9.3g}  "
                      f"{'yes' if r['used'] else 'no'}"
                      f"{'  (model fail)' if r['model_fail'] else ''}")
        for e in ev:
            by_key[e.feature_id].flags.append(f"side_product:{test}")

    n_sup = resolve_by_label_support(asg, args.label)
    print(f"isomeric end-group readings resolved by labelled-glycan support: {n_sup} species")
    cls = classify(asg, args.label)
    n_ox = reclassify_oxonium(asg, cls, ppm=args.ppm)
    print(f"oxonium ions reclassified as in-source fragments: {n_ox}")
    total = sum(f.intensity for f in feats)
    print(f"\nfeature intensity by class (n features, share of {total:.4g}):")
    for k in CLASSES:
        sub = [f for f in feats if cls.get(f.feature_id) == k]
        share = 100 * sum(f.intensity for f in sub) / total if total else 0.0
        print(f"  {k:24s} {len(sub):5d}  {share:5.1f}%")

    sp_cls = {a.species.species_id: cls[a.species.members[0][0].feature_id] for a in asg}
    print("\nspecies intensity by class of its own ions, split at q = 0.05:")
    for k in CLASSES:
        ids = [sid for sid, c in sp_cls.items() if c == k]
        if not ids:
            continue
        sub = [s for s in species if s.species_id in ids]
        ok = sum(s.intensity for s in sub if q_of[s.species_id][1] <= 0.05)
        rest = sum(s.intensity for s in sub) - ok
        print(f"  {k:24s} q<=0.05 {100 * ok / tot_int:5.1f}%   other {100 * rest / tot_int:5.1f}%")

    if fl:
        dec_species = [group_species(feats, ppm=args.ppm, rt_tol=args.rt_tol, carriers=args.carriers, adduct_by_mass=args.adduct_direction == "mass", extra_relations=learned, decoy_shift=d,
                                     family_cut=cut if shifts else None)
                       for d in (shifts or [0.41])]
        validate_fld(asg, species, sp_cls, q_of, fl[0], args, dec_species)

    print("\nstrongest unassigned features (delta = neutral minus co-eluting assigned species):")
    for f, delta, near in unassigned_report(asg, cls):
        d = f"{delta:+10.4f}" if np.isfinite(delta) else "         -"
        print(f"  {f.mz:10.4f} z={f.charge} {f.rt:7.3f} min {f.intensity:11.0f}  {d}  {near}")

    sp_of = {f.feature_id: (a.species.species_id, form) for a in asg for f, form in a.species.members}
    best = {a.species.species_id: "; ".join(f"{c.name}({c.end_group}){'[' + ','.join(c.flags) + ']' if c.flags else ''}"
                                            for c in a.matches) for a in asg}
    with (args.out / "census_features.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["feature_id", "mz", "charge", "rt_min", "intensity", "species", "ion_form",
                    "class", "matches", "species_target_ppm", "species_q", "run_status"])
        for f in sorted(feats, key=lambda f: -f.intensity):
            sid, form = sp_of[f.feature_id]
            w.writerow([f.feature_id, f"{f.mz:.4f}", f.charge, f"{f.rt:.3f}", f"{f.intensity:.0f}",
                        sid, form, cls[f.feature_id], best[sid], f"{q_of[sid][0]:.2f}",
                        "" if np.isnan(q_of[sid][1]) else f"{q_of[sid][1]:.4f}", run_status])
    print(f"table: {args.out / 'census_features.tsv'}")

    with (args.out / "census_run.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["key", "value"])
        for k, v in (("glyverity_version", __version__), ("run", args.run), ("label", args.label),
                     ("window_min", f"{lo:g}-{hi:g}"), ("ppm", args.ppm),
                     ("features", len(feats)), ("species", len(species)),
                     ("confident_q005", int(np.sum(qv <= 0.05))),
                     ("band_15_30_target", n_t), ("band_15_30_decoy_mean", f"{n_d:.2f}"),
                     ("band_15_30_p", f"{band_p['15-30 ppm']:.3g}"),
                     ("band_30_50_target", n_t2), ("band_30_50_decoy_mean", f"{n_d2:.2f}"),
                     ("band_30_50_p", f"{band_p['30-50 ppm']:.3g}"), ("run_status", run_status)):
            w.writerow([k, v])
        if ent is not None:
            w.writerow(["entrapment_r_eff", f"{ent['r_eff']:.4f}"])
            w.writerow(["entrapment_r_size", f"{ent['r_size']:.4f}"])
            for a, v in ent["alpha"].items():
                for k2 in ("n_target", "n_entrapment"):
                    w.writerow([f"entrapment_q{a:g}_{k2}", v[k2]])
                for k2 in ("fdp_combined", "fdp_lower"):
                    w.writerow([f"entrapment_q{a:g}_{k2}", f"{v[k2]:.4f}"])
    print(f"run summary: {args.out / 'census_run.tsv'}")

    by_id = {a.species.species_id: a for a in asg}
    gv = []
    for sp in species:
        if sp_cls.get(sp.species_id) != "labelled glycan" or not q_of[sp.species_id][1] <= 0.05:
            continue
        live = [c for c in by_id[sp.species_id].matches if not c.flags and c.end_group == args.label]
        prot = [f for f, form in sp.members if form == "H"]
        if len(live) != 1 or not prot:
            continue
        gv.append((live[0].composition, [f.charge for f in prot],
                   min(f.rt for f in prot), max(f.rt for f in prot)))
    n_gv = glyvas_targets(gv, args.label, args.out / "glyvas_targets.csv")
    print(f"GlyVAS targets: {n_gv} ions of {len(gv)} confident {args.label} glycans -> "
          f"{args.out / 'glyvas_targets.csv'}")
    return 0


def write_entrapment_hits(path, species, smass, ent, ttable, elib, ppm, alpha=0.05) -> int:
    """List the entrapment discoveries (q <= alpha in the combined search), one row each.

    Gives the entrapment composition and end group behind the match, the nearest original
    target with its signed error and mass difference in Da (a recurring difference points to an
    unmodelled ion form of a real glycan), and the species' charges, ion forms, apex time and
    intensity.
    """
    rows = sorted(ttable, key=lambda r: r[0])
    tm = np.array([r[0] for r in rows])
    em = tm + PENT_RESIDUE
    keep = best_errors(em, tm) > 2 * ppm
    erows = [(m + PENT_RESIDUE, iso, g) for (m, iso, g), k in zip(rows, keep) if k]
    emass = np.array([r[0] for r in erows])
    hits = np.flatnonzero((ent["q"] <= alpha) & ent["is_entrapment"])
    with Path(path).open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["species_id", "neutral_mass", "rt_min", "intensity", "charges", "ion_forms",
                    "q_combined", "entrapment_match", "entrapment_group", "entrapment_ppm",
                    "nearest_target", "target_group", "target_ppm", "delta_to_target_da"])
        for i in hits:
            s, m = species[i], smass[i]
            j = int(np.argmin(np.abs(emass - m)))
            k = int(np.argmin(np.abs(tm - m)))
            em_, eiso, eg = erows[j]
            tm_, tiso, tg = rows[k]
            name = composition_string(eiso[0]) + "Pent1"
            zs = ",".join(sorted({str(f.charge) for f, form in s.members}))
            forms = ",".join(sorted({form for f, form in s.members}))
            w.writerow([s.species_id, f"{m:.4f}", f"{s.rt:.3f}", f"{s.intensity:.0f}", zs, forms,
                        f"{ent['q'][i]:.4f}", name, eg, f"{(m - em_) / em_ * 1e6:+.2f}",
                        composition_string(tiso[0]), tg, f"{(m - tm_) / tm_ * 1e6:+.1f}",
                        f"{m - tm_:+.4f}"])
    print(f"entrapment discoveries (q <= {alpha:g}): {len(hits)} -> {path}")
    return len(hits)


def validate_fld(asg, species, sp_cls, q_of, trace, args, dec_species=()) -> None:
    """Compare MS shares of confident labelled glycans with FLD peak-area shares."""
    by_id = {a.species.species_id: a for a in asg}
    rows = []
    for s in species:
        if sp_cls.get(s.species_id) != "labelled glycan" or not q_of[s.species_id][1] <= 0.05:
            continue
        live = [c for c in by_id[s.species_id].matches if not c.flags and c.end_group == args.label]
        if len(live) != 1:
            continue
        prot = [f.intensity for f, form in s.members if form == "H"]
        anchor = max((f for f, form in s.members if form == "H"), key=lambda f: f.intensity)
        dec = []
        for dsp in dec_species:  # intensity of the decoy-grouped species holding the same ion
            hold = next((x for x in dsp if any(f.feature_id == anchor.feature_id
                                                for f, _ in x.members)), None)
            if hold is None:
                dec.append(anchor.intensity)
            else:
                dec.append(hold.intensity if args.offsets == "absorb" else hold.quant_intensity)
        quant = s.intensity if args.offsets == "absorb" else s.quant_intensity
        rows.append((s, live[0], sum(prot), max(prot), quant,
                     float(np.mean(dec)) if dec else float("nan")))
    if len(rows) < 3:
        print("\nFLD validation: fewer than 3 confident labelled glycans, skipped")
        return
    times, values = np.asarray(trace.times), np.asarray(trace.values)
    wins = windows_for(times, values, [r[0].rt - args.lag for r in rows])
    wins = [w for w in wins if w.area > 0]
    fld = [w.area for w in wins]
    meas = {}
    for k, name in ((3, "strongest ion"), (2, "protonated ions"), (4, "all assigned ions"),
                    (5, "decoy-grouped ions")):
        meas[name] = [sum(rows[i][k] for i in w.members) for w in wins]
    sia = []
    for w in wins:
        top = max(w.members, key=lambda i: rows[i][4])
        comp = rows[top][1].composition
        sia.append(comp.get("NeuAc", 0) + comp.get("NeuGc", 0))
    print(f"\nFLD validation: {len(rows)} confident {args.label} glycans (q <= 0.05) in "
          f"{len(wins)} FLD peaks")
    print("  MS measure            TV distance to FLD   slope log10(MS/FLD) per sialic acid")
    for name, v in meas.items():
        print(f"  {name:<20}  {total_variation(v, fld):18.3f}   "
              f"{log_ratio_slope(v, fld, sia):+10.3f}")
    d, lo, hi = bootstrap_tv_difference(meas["protonated ions"], meas["all assigned ions"], fld)
    print(f"  TV(protonated) - TV(all assigned) = {d:+.3f} (95% bootstrap over peaks "
          f"{lo:+.3f} to {hi:+.3f}); positive = cleaning moves MS toward FLD")
    d, lo, hi = bootstrap_tv_difference(meas["decoy-grouped ions"], meas["all assigned ions"], fld)
    print(f"  TV(decoy-grouped) - TV(all assigned) = {d:+.3f} ({lo:+.3f} to {hi:+.3f}); "
          f"positive = real relations beat chance relations")
    base = np.asarray(meas["protonated ions"])
    extra = np.asarray(meas["all assigned ions"]) - base
    obs, med, pval = permutation_test(base, extra, fld)
    print(f"  shuffle control: extra ions moved to random peaks give median TV {med:.3f} vs "
          f"{obs:.3f} as assigned (p = {pval:.4f}, 5000 shuffles); small p = assignment matters")
    fs = shares(fld)
    ps, al = shares(meas["protonated ions"]), shares(meas["all assigned ions"])
    path = args.out / "fld_validation.tsv"
    with path.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["fld_start", "fld_end", "fld_apex", "species", "sialic_acids",
                    "fld_share", "ms_protonated_share", "ms_all_share", "fld_area",
                    "ms_protonated", "ms_all"])
        for k, win in enumerate(wins):
            names = "; ".join(f"{rows[i][1].name}@{rows[i][0].rt:.2f}" for i in win.members)
            w.writerow([f"{win.start:.3f}", f"{win.end:.3f}", f"{win.apex:.3f}", names, sia[k],
                        f"{fs[k]:.4f}", f"{ps[k]:.4f}", f"{al[k]:.4f}", f"{fld[k]:.6g}",
                        f"{meas['protonated ions'][k]:.6g}", f"{meas['all assigned ions'][k]:.6g}"])
    print("  FLD peak  sialic  FLD share  MS protonated  MS all ions   species")
    for k in np.argsort(-fs):
        names = ", ".join(rows[i][1].name for i in wins[k].members)
        print(f"  {wins[k].apex:7.3f}  {sia[k]:6d}  {fs[k]:9.3f}  {ps[k]:13.3f}  {al[k]:11.3f}   "
              f"{names}")
    print(f"  table: {path}")


if __name__ == "__main__":
    raise SystemExit(main())
