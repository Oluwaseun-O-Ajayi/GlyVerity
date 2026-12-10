"""Tests for glyverity.census on hand-built features."""

import numpy as np
import pytest

from glyverity import chemistry as ch
from glyverity.census import assign_species, classify, group_species, neutral_for
from glyverity.features import MSFeature

TAG = ch.formula_mass({"C": 3, "H": 9, "N": 1}) - ch.ATOMIC_MASS["O"]
GROUPS = {"2-AB": ch.LABELS["2-AB"].added_mass, "free": 0.0, "tag": TAG}
A3S2 = {"Hex": 6, "HexNAc": 5, "NeuAc": 2}


def _f(fid, neutral, z, rt, inten, carriers=None):
    return MSFeature(fid, ch.mz(neutral, z, carriers), z, rt, inten, 4)


def test_charge_states_and_adduct_grouped():
    m = ch.glycan_neutral_mass(A3S2, "2-AB")
    feats = [_f(0, m, 2, 31.70, 5e6), _f(1, m, 3, 31.71, 3e6),
             _f(2, m, 2, 31.70, 8e5, {"H+": 1, "Na+": 1}), _f(3, 1500.0, 2, 20.0, 1e5)]
    sp = group_species(feats)
    assert len(sp) == 2
    main = max(sp, key=lambda s: s.intensity)
    assert sorted(form for _, form in main.members) == ["1Na", "H", "H"]
    assert main.neutral_mass == pytest.approx(m, rel=1e-9)


def test_sodium_adduct_with_two_charge_states_absorbed():
    m = ch.glycan_neutral_mass(A3S2, "2-AB")
    feats = [_f(0, m, 2, 31.75, 1.7e6), _f(1, m, 3, 31.70, 1.7e6),
             _f(2, m, 2, 31.70, 9.7e5, {"H+": 1, "Na+": 1}),
             _f(3, m, 3, 31.70, 3e5, {"H+": 2, "Na+": 1})]
    sp = group_species(feats)
    assert len(sp) == 1
    assert sorted(form for _, form in sp[0].members) == ["1Na", "1Na", "H", "H"]


def test_charge_states_0p14_min_apart_grouped():
    m = ch.glycan_neutral_mass({"Hex": 6, "HexNAc": 5, "NeuAc": 3}, "2-AB")
    sp = group_species([_f(0, m, 3, 36.837, 2.2e6), _f(1, m, 2, 36.695, 1.1e6)])
    assert len(sp) == 1


def test_neutral_for_adduct():
    m = 2000.0
    f = _f(0, m, 3, 10.0, 1.0, {"H+": 2, "Na+": 1})
    assert neutral_for(f, "Na+", 1) == pytest.approx(m)


def test_assign_and_classify():
    m_ab = ch.glycan_neutral_mass(A3S2, "2-AB")
    m_tag = ch.composition_mass(A3S2) + ch.WATER + TAG
    feats = [_f(0, m_ab, 2, 31.70, 5e6), _f(1, m_ab, 2, 31.70, 8e5, {"H+": 1, "Na+": 1}),
             _f(2, m_tag, 2, 30.65, 2e6), _f(3, 1234.5678, 2, 25.0, 1e5)]
    asg = assign_species(group_species(feats), [A3S2, {"Hex": 5, "HexNAc": 4}], GROUPS)
    cls = classify(asg, "2-AB")
    assert cls[0] == "labelled glycan"
    assert cls[1] == "adduct ion of a species"
    assert cls[2] == "other end group"  # before the series layer flags it
    assert cls[3] == "unassigned"


def test_end_to_end_synthetic():
    np = pytest.importorskip("numpy")
    oms = pytest.importorskip("pyopenms")
    from glyverity.candidates import Candidate  # noqa: F401
    from glyverity.features import find_features, to_msexperiment
    from glyverity.layers import InSourceFragment

    def env(formula, z, carriers=None):
        ef = oms.EmpiricalFormula(ch.formula_string(formula))
        iso = ef.getIsotopeDistribution(oms.CoarseIsotopePatternGenerator(6)).getContainer()
        m0 = ch.mz(ef.getMonoWeight(), z, carriers)
        ab = np.array([p.getIntensity() for p in iso])
        return np.array([m0 + k * 1.0033548378 / z for k in range(len(ab))]), ab / ab.max()

    ab_net = ch.label_net_formula("2-AB")
    tag_net = {"C": 3, "H": 9, "N": 1, "O": -1}
    a3s2 = ch.glycan_formula(A3S2, ab_net)
    frag = ch.glycan_formula({"Hex": 5, "HexNAc": 5, "NeuAc": 1}, ab_net)
    tag = ch.glycan_formula(A3S2, tag_net)
    planted = [(a3s2, 2, None, 31.7, 1e6), (a3s2, 3, None, 31.7, 6e5),
               (a3s2, 2, {"H+": 1, "Na+": 1}, 31.7, 1.5e5), (frag, 2, None, 31.7, 4e4),
               (tag, 2, None, 30.65, 4e5)]
    rng = np.random.default_rng(1)
    scans = []
    for t in np.arange(29.5, 33.0, 0.017):
        mzs, its = [rng.uniform(400, 2000, 30)], [rng.uniform(50, 300, 30)]
        for f, z, car, rt, amp in planted:
            h = amp * np.exp(-((t - rt) / 0.08) ** 2)
            if h > 100:
                mz, a = env(f, z, car)
                mzs.append(mz)
                its.append(a * h)
        scans.append((t, np.concatenate(mzs), np.concatenate(its)))

    feats = find_features(to_msexperiment(scans), noise=20)
    asg = assign_species(group_species(feats), [A3S2, {"Hex": 5, "HexNAc": 5, "NeuAc": 1}],
                         GROUPS)
    cands = [c for a in asg for c in a.matches]
    by_key = {c.key: c for c in cands}
    for e in InSourceFragment(rt_tol=0.1).evaluate(cands):
        by_key[e.feature_id].flags.append("isf")
    cls = classify(asg, "2-AB")
    got = {}
    for f in feats:
        got.setdefault(cls[f.feature_id], []).append(round(f.mz, 2))
    assert len(got["labelled glycan"]) == 2          # 2+ and 3+ of A3S2 2-AB
    assert len(got["adduct ion of a species"]) == 1  # [M+H+Na]2+
    assert len(got["in-source fragment"]) == 1
    assert len(got["other end group"]) == 1          # tag form (series needs >= 3 compositions)
    assert "unassigned" not in got


def test_repair_split_envelope():
    from glyverity.annotate import ISOTOPE_SPACING
    from glyverity.census import repair_charges
    mono = 1519.5226
    feats = [MSFeature(0, mono, 1, 36.742, 1.8e5, 1),
             MSFeature(1, mono + ISOTOPE_SPACING / 2, 1, 36.742, 2.3e5, 1),
             MSFeature(2, 700.0, 1, 36.742, 1e4, 1)]
    out, n = repair_charges(feats)
    assert n == 1
    z2 = [f for f in out if f.charge == 2]
    assert len(z2) == 1 and z2[0].mz == mono and z2[0].intensity == pytest.approx(4.1e5)


def test_mixed_salt_adduct_absorbed():
    m = ch.glycan_neutral_mass({"Hex": 6, "HexNAc": 5, "NeuAc": 2}, "2-AB")
    na, k = ch.CHARGE_CARRIERS["Na+"], ch.CHARGE_CARRIERS["K+"]
    p = ch.PROTON_MASS
    salt = m + 2 * (na - p) + (k - p)  # 2 Na + 1 K replacing 3 H (one as a neutral salt)
    feats = [_f(0, m, 2, 31.70, 3e6), _f(1, salt, 2, 31.80, 2e5)]
    sp = group_species(feats)
    assert len(sp) == 1
    assert any(form.startswith("2Na+1K") for _, form in sp[0].members)


def test_oxonium_list_contains_neuac_hex_hexnac():
    from glyverity.census import oxonium_ions
    ions = dict(oxonium_ions())
    assert ions["Hex1HexNAc1NeuAc1"] == pytest.approx(657.2349, abs=1e-4)
    assert ions["HexNAc1"] == pytest.approx(204.0867, abs=1e-4)


def test_isf_with_isotope_error_is_fragment_not_adduct():
    a3s3 = {"Hex": 6, "HexNAc": 5, "NeuAc": 3}
    m = ch.glycan_neutral_mass(a3s3, "2-AB")
    frag = m - ch.RESIDUE_MASS["NeuAc"] + 1.0033548378  # -NeuAc, monoisotopic picked +1
    feats = [_f(0, m, 3, 36.84, 2.2e6), _f(1, frag, 2, 36.70, 1.4e5)]
    asg = assign_species(group_species(feats), [a3s3], GROUPS)
    cls = classify(asg, "2-AB")
    assert cls[0] == "labelled glycan"
    assert cls[1] == "in-source fragment"


def test_repair_merges_peaks_0p26_min_apart():
    from glyverity.annotate import ISOTOPE_SPACING
    from glyverity.census import repair_charges
    feats = [MSFeature(0, 1194.4162, 1, 23.797, 2.7e5, 1),
             MSFeature(1, 1194.4162 + ISOTOPE_SPACING / 2, 1, 23.541, 2.9e5, 1)]
    out, n = repair_charges(feats)
    assert n == 1 and out[0].charge == 2


def test_lone_1plus_feature_read_as_2plus_salt():
    # A3S3 with one Na and one K replacing protons; OpenMS saw one peak and called it 1+
    m = ch.glycan_neutral_mass({"Hex": 6, "HexNAc": 5, "NeuAc": 3}, "2-AB")
    salt_mz = ch.mz(m, 2, {"Na+": 1, "K+": 1})  # true 2+ ion
    parent = [_f(0, m, 2, 36.70, 2e6), _f(1, m, 3, 36.72, 3e6)]
    lone = MSFeature(2, salt_mz, 1, 36.80, 2e5, 1)
    sp = group_species([*parent, lone])
    assert len(sp) == 1
    forms = [form for _, form in sp[0].members]
    assert any("read as 2+" in f for f in forms)


def test_decoy_shift_breaks_real_adduct_relation():
    from glyverity.census import absorption_stats
    m = ch.glycan_neutral_mass(A3S2, "2-AB")
    feats = [_f(0, m, 2, 31.70, 5e6), _f(1, m, 2, 31.70, 8e5, {"H+": 1, "Na+": 1})]
    assert absorption_stats(group_species(feats))["n"] == 1
    assert absorption_stats(group_species(feats, decoy_shift=0.41))["n"] == 0


def test_noncovalent_dimer_absorbed_and_classified():
    from glyverity.census import absorption_stats
    m = ch.glycan_neutral_mass({"Hex": 6, "HexNAc": 5, "NeuAc": 3}, "2-AB")
    dimer = 2 * m + (ch.ATOMIC_MASS["Na"] - ch.ATOMIC_MASS["H"]) + 2 * 1.0033548378
    feats = [_f(0, m, 2, 36.79, 2e6), _f(1, m, 3, 36.80, 3e6), _f(2, dimer, 3, 36.84, 6e4)]
    sp = group_species(feats)
    assert len(sp) == 1
    assert "dimer:2M+1Na M+2" in [form for _, form in sp[0].members]
    asg = assign_species(sp, [{"Hex": 6, "HexNAc": 5, "NeuAc": 3}], GROUPS)
    assert classify(asg, "2-AB")[2] == "dimer ion"
    assert absorption_stats(group_species(feats, decoy_shift=0.41))["n"] == 0


def test_dimer_needs_measured_charge():
    from glyverity.census import absorption_stats
    m = ch.glycan_neutral_mass({"Hex": 6, "HexNAc": 5, "NeuAc": 3}, "2-AB")
    dimer = 2 * m + (ch.ATOMIC_MASS["Na"] - ch.ATOMIC_MASS["H"])
    parent = [_f(0, m, 2, 36.79, 2e6), _f(1, m, 3, 36.80, 3e6)]
    one_peak = MSFeature(2, ch.mz(dimer, 3, {"H+": 2, "Na+": 1}), 3, 36.84, 6e4, 1)
    st = absorption_stats(group_species([*parent, one_peak]))
    assert st["n:dimer"] == 0
    # lone 1+ at the m/z of [2M+2H+...]2+ must not be re-read as a dimer
    lone = MSFeature(3, (dimer + 2 * ch.PROTON_MASS) / 2, 1, 36.84, 6e4, 1)
    st = absorption_stats(group_species([*parent, lone]))
    assert st["n:dimer"] == 0


def test_family_counts():
    from glyverity.census import absorption_stats
    m = ch.glycan_neutral_mass(A3S2, "2-AB")
    feats = [_f(0, m, 2, 31.70, 5e6), _f(1, m, 2, 31.70, 8e5, {"H+": 1, "Na+": 1}),
             _f(2, m + 1.0033548378, 3, 31.71, 4e5)]
    st = absorption_stats(group_species(feats))
    assert st["n:adduct"] == 1
    assert st["n:isotope"] == 1


def test_family_cutoffs_tighten_a_chance_dominated_family():
    from glyverity.census import family_cutoffs
    rng = np.random.default_rng(0)
    # adduct: 100 true matches within 2 ppm, decoys uniform; isf: target looks like decoys
    target = [("adduct", e) for e in rng.uniform(0, 0.2, 100)] + \
             [("isf_other", e) for e in rng.uniform(0, 1, 20)]
    decoys = [[("adduct", e) for e in rng.uniform(0, 1, 5)] +
              [("isf_other", e) for e in rng.uniform(0, 1, 18)] for _ in range(4)]
    cut = family_cutoffs(target, decoys, fdr=0.05)
    assert 0.15 <= cut["adduct"] <= 0.2
    assert cut["isf_other"] < 0.1
    assert cut["dimer"] == 0.0


def test_family_cut_uses_mass_and_time():
    m = ch.glycan_neutral_mass(A3S2, "2-AB")
    na = m + (ch.ATOMIC_MASS["Na"] - ch.ATOMIC_MASS["H"])
    off_mass = [_f(0, m, 2, 31.70, 5e6), _f(1, na + m * 4e-6, 2, 31.70, 8e5)]  # 4 ppm, same RT
    off_time = [_f(0, m, 2, 31.70, 5e6), _f(1, na, 2, 31.80, 8e5)]  # 0 ppm, 0.10 min later
    assert len(group_species(off_mass)) == 1
    assert len(group_species(off_mass, family_cut={"adduct": 0.2})) == 2
    assert len(group_species(off_time, family_cut={"adduct": 0.2})) == 2
    assert len(group_species(off_time, family_cut={"adduct": 0.5})) == 1


def test_absorbed_member_does_not_block_reread_and_keeps_its_form():
    m = ch.glycan_neutral_mass({"Hex": 6, "HexNAc": 5, "NeuAc": 3}, "2-AB")
    two_na = m + 2 * (ch.ATOMIC_MASS["Na"] - ch.ATOMIC_MASS["H"])
    lone_mz = (two_na + 2 * ch.PROTON_MASS) / 2  # true 2+ salt seen as one 1+ peak
    parent = [_f(0, m, 2, 36.50, 2e6), _f(1, m, 3, 36.50, 3e6)]
    lone = MSFeature(2, lone_mz, 1, 36.70, 2e5, 1)
    # an ion that co-elutes with the lone feature only (0.40 min from the parent), absorbed first
    tiny = MSFeature(3, lone_mz + 1.0033548378, 1, 36.90, 5e3, 1)
    sp = group_species([*parent, lone, tiny])
    assert len(sp) == 1
    forms = {f.feature_id: form for f, form in sp[0].members}
    assert "read as 2+" in forms[2]
    assert forms[3].startswith("isotope+1 via ")


def test_isf_families_split_by_loss():
    from glyverity.census import relation_family
    assert relation_family("isf:-NeuAc M+1") == "isf_sia"
    assert relation_family("isf:-Hex+NeuAc") == "isf_sia"
    assert relation_family("isf:-Hex") == "isf_other"
    assert relation_family("isf:-H2O M+2") == "isf_other"
    assert relation_family("isf:-NeuAc (read as 2+)") == "reread"
    assert relation_family("1K") == "adduct"
    assert relation_family("1Na") == "adduct"
    assert relation_family("2Na") == "adduct_multi"
    assert relation_family("1Na+1K") == "adduct_multi"
    assert relation_family("1Na M+1") == "adduct_multi"


def test_single_family_decoy_keeps_real_adducts():
    from glyverity.census import absorption_stats
    m = ch.glycan_neutral_mass(A3S2, "2-AB")
    feats = [_f(0, m, 2, 31.70, 5e6), _f(1, m, 2, 31.70, 8e5, {"H+": 1, "Na+": 1})]
    st = absorption_stats(group_species(feats, decoy_shift=0.41, decoy_families=["isf_sia"]))
    assert st["n:adduct"] == 1
    st = absorption_stats(group_species(feats, decoy_shift=0.41, decoy_families=["adduct"]))
    assert st["n:adduct"] == 0


def test_isomeric_end_group_readings_resolved_by_label_support():
    from glyverity.census import resolve_by_label_support
    tag = ch.formula_mass({"C": 3, "H": 9, "N": 1}) - ch.ATOMIC_MASS["O"]
    nh3 = ch.formula_mass({"N": 1, "H": 3}) - ch.ATOMIC_MASS["O"]
    fa2 = {"Hex": 5, "HexNAc": 4, "dHex": 1}
    odd = {"Hex": 5, "HexNAc": 3, "NeuGc": 1}
    m_fa2 = ch.composition_mass(fa2) + ch.WATER
    m_odd = ch.composition_mass(odd) + ch.WATER
    assert abs((m_fa2 + nh3) - (m_odd + tag)) < 1e-6  # identical formulas
    groups = {"2-AB": ch.LABELS["2-AB"].added_mass, "NH3-RA": nh3, "C3H9N-RA": tag}
    lab = ch.glycan_neutral_mass(fa2, "2-AB")
    feats = [_f(0, lab, 2, 26.2, 5e6), _f(1, lab, 3, 26.2, 2e6),
             _f(2, m_fa2 + nh3, 2, 38.2, 4e5), _f(3, m_fa2 + nh3, 3, 38.2, 1e5)]
    asg = assign_species(group_species(feats), [fa2, odd], groups)
    assert resolve_by_label_support(asg, "2-AB") == 1
    cls = classify(asg, "2-AB")
    assert cls[2] == "other end group"
    live = [c for a in asg for c in a.matches if not c.flags and c.end_group != "2-AB"]
    assert [(c.name, c.end_group) for c in live] == [("Hex5HexNAc4dHex1", "NH3-RA")]


def test_dimethylammonium_adduct_only_with_carrier():
    m = ch.glycan_neutral_mass({"Hex": 3, "HexNAc": 4, "dHex": 1}, "RFMS")
    feats = [_f(0, m, 2, 16.43, 9.4e7),
             _f(1, m, 2, 16.43, 8.1e7, {"H+": 1, "C2H8N+": 1})]
    default = group_species(feats)
    assert len(default) == 2  # +C2H7N is not a default relation
    sp = group_species(feats, carriers=("Na", "K", "NH4", "C2H8N"))
    assert len(sp) == 1 and len(sp[0].members) == 2
    assert sp[0].neutral_mass == pytest.approx(m, abs=1e-3)


def test_exchange_combos_default_unchanged():
    from glyverity.layers import ADDUCT_EXCHANGE, exchange_combos
    combos = exchange_combos(4)
    assert len(combos) == 34  # (4+3 choose 3) - 1 mixtures of Na, K, NH4
    assert all("C2H8N" not in c for c, _ in combos)
    assert len(exchange_combos(4, ("Na", "K", "NH4", "C2H8N"))) == 69
    assert ADDUCT_EXCHANGE["C2H8N"] == pytest.approx(45.0578, abs=1e-4)
    with pytest.raises(ValueError):
        exchange_combos(4, ("Li",))


def test_target_nominal_matches_rounded_exact_mass():
    from glyverity.census import target_nominal, target_table
    comps = [{"Hex": 5, "HexNAc": 4}, {"Hex": 5, "HexNAc": 4, "dHex": 1, "NeuAc": 2}]
    groups = {"2-AB": ch.LABELS["2-AB"].added_mass, "free": 0.0}
    rows = target_table(comps, groups)
    nom = target_nominal(comps, groups)
    assert len(nom) == len(rows)
    for (m, _, _), n in zip(rows, nom):
        assert abs(m - n) < 1.5 and n == round(m - m * 0.00035)  # defect below 1.5 Da here


def test_learned_relation_absorbs_and_has_its_own_family():
    from glyverity.census import known_offsets, relation_family
    m = ch.glycan_neutral_mass({"Hex": 3, "HexNAc": 4, "dHex": 1}, "RFMS")
    feats = [_f(0, m, 2, 16.43, 9.4e7), _f(1, m + 83.9529, 2, 16.43, 7.0e5)]
    assert len(group_species(feats)) == 2
    rec = []
    sp = group_species(feats, extra_relations=[("+83.953", 83.9529)], record=rec)
    assert len(sp) == 1 and sp[0].members[1][1] == "learned:+83.953"
    assert rec[0][0] == "learned" and relation_family("learned:+83.953") == "learned"
    k = known_offsets()
    assert min(abs(x - 37.9559) for x in k) < 1e-3  # K exchange is known
    assert min(abs(x - 83.9529) for x in k) > 0.01  # the learned offset is not


def test_learned_ions_grouped_but_not_in_quantity():
    m = ch.glycan_neutral_mass({"Hex": 3, "HexNAc": 4, "dHex": 1}, "RFMS")
    feats = [_f(0, m, 2, 16.43, 9.0e7), _f(1, m + 83.9529, 2, 16.43, 1.0e6),
             _f(2, m, 2, 16.43, 2.0e6, {"H+": 1, "K+": 1})]
    sp = group_species(feats, extra_relations=[("+83.953", 83.9529)])
    assert len(sp) == 1
    s = sp[0]
    assert s.intensity == pytest.approx(9.3e7)
    assert s.quant_intensity == pytest.approx(9.2e7)  # K adduct counted, learned ion not


def test_zero_family_cutoffs_keep_charge_state_species_only():
    """family_cut of 0 for every family leaves pass-2 relations unused (used by --offset-diag)."""
    from glyverity import chemistry as ch
    from glyverity.census import FAMILIES, group_species
    from glyverity.features import MSFeature

    P = ch.PROTON_MASS
    m = 1773.7211
    feats = [MSFeature(1, (m + 2 * P) / 2, 2, 16.40, 1e8, 3),
             MSFeature(2, m + P, 1, 16.40, 1e6, 3),
             MSFeature(3, (m + 21.98194 + 2 * P) / 2, 2, 16.40, 1e6, 3)]  # Na adduct
    full = group_species(feats)
    assert len(full) == 1
    only = group_species(feats, family_cut={f: 0.0 for f in FAMILIES})
    assert len(only) == 2 and sorted(len(s.members) for s in only) == [1, 2]


def test_calcium_exchange_mass():
    from glyverity.layers import ADDUCT_EXCHANGE
    # one Ca2+ in place of two H+: 40Ca - 2 H = 37.94694
    assert ADDUCT_EXCHANGE["Ca"] == pytest.approx(37.94694, abs=1e-5)


def _ca2(fid, neutral, rt, inten):
    """[M+Ca]2+ feature."""
    return MSFeature(fid, (neutral + ch.ATOMIC_MASS["Ca"] - 2 * ch.ELECTRON_MASS) / 2, 2, rt, inten, 4)


def test_stronger_adduct_ion_kept_apart_by_intensity_direction():
    m = ch.glycan_neutral_mass({"Hex": 5, "HexNAc": 4, "NeuAc": 1}, "RFMS")
    feats = [_f(0, m, 1, 22.51, 9e7), _ca2(1, m, 22.51, 1.5e8)]
    sp = group_species(feats, carriers=("Na", "K", "NH4", "Ca"))
    assert len(sp) == 2  # the weaker protonated ion cannot be an adduct of the stronger one
    heavy = max(sp, key=lambda s: s.neutral_mass)
    assert heavy.neutral_mass == pytest.approx(m + 37.94694, abs=2e-3)


def test_stronger_adduct_ion_joins_protonated_reading_by_mass_direction():
    m = ch.glycan_neutral_mass({"Hex": 5, "HexNAc": 4, "NeuAc": 1}, "RFMS")
    feats = [_f(0, m, 1, 22.51, 9e7), _ca2(1, m, 22.51, 1.5e8),
             _f(2, m, 2, 22.52, 4e7, {"H+": 1, "Na+": 1})]
    sp = group_species(feats, carriers=("Na", "K", "NH4", "Ca"), adduct_by_mass=True)
    assert len(sp) == 1
    s = sp[0]
    assert s.neutral_mass == pytest.approx(m, abs=1e-3)
    assert sorted(form for _, form in s.members) == ["1Ca", "1Na", "H"]
    assert s.protonated_intensity == pytest.approx(9e7)
    # without Ca as a carrier the Ca form still joins, read as K (K - H is 9 mDa above Ca - 2H,
    # 3.9 ppm at this mass), so the carrier list sets the label, the direction sets the grouping
    sp2 = group_species(feats, adduct_by_mass=True)
    assert len(sp2) == 1
    assert sorted(form for _, form in sp2[0].members) == ["1K", "1Na", "H"]


def test_mass_direction_leaves_weaker_adducts_as_before():
    m = ch.glycan_neutral_mass(A3S2, "2-AB")
    feats = [_f(0, m, 2, 31.70, 5e6), _f(1, m, 3, 31.71, 3e6),
             _f(2, m, 2, 31.70, 8e5, {"H+": 1, "Na+": 1}), _f(3, 1500.0, 2, 20.0, 1e5)]
    a = group_species(feats)
    b = group_species(feats, adduct_by_mass=True)
    assert [(s.neutral_mass, sorted(f for _, f in s.members)) for s in a] == \
           [(s.neutral_mass, sorted(f for _, f in s.members)) for s in b]


def test_mass_direction_does_not_fold_a_glycan_into_its_nh3_loss_fragment():
    m = ch.glycan_neutral_mass({"Hex": 5, "HexNAc": 4, "NeuAc": 1}, "RFMS")
    nh3 = ch.formula_mass({"N": 1, "H": 3})
    feats = [_f(0, m, 1, 22.66, 2.6e9), _f(1, m - nh3, 1, 22.66, 3e7)]
    # a decoy-calibrated cutoff can reject the fragment's own reading (H2O loss, M+1, 8.7 ppm)
    cut = {"isf_other": 0.2}
    sp = group_species(feats, carriers=("Na", "K", "NH4", "Ca"), adduct_by_mass=True,
                       family_cut=cut)
    strong = max(sp, key=lambda s: s.intensity)
    assert strong.neutral_mass == pytest.approx(m, abs=1e-3)
    assert strong.protonated_intensity == pytest.approx(2.6e9)  # the glycan stays the molecule


def test_calcium_enters_alone():
    from glyverity.layers import exchange_combos
    with_ca = exchange_combos(4, ("Na", "K", "NH4", "Ca"))
    assert len(with_ca) == len(exchange_combos(4)) + 1
    assert [c for c, _ in with_ca if "Ca" in c] == [{"Ca": 1}]
