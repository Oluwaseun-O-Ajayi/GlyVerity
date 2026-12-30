from glyverity import chemistry as ch
from glyverity.annotate import composition_string
from glyverity.candidates import group_isomeric


def test_oacetyl_mass_and_name():
    base = {"Hex": 5, "HexNAc": 4, "NeuAc": 1}
    oac = dict(base, OAc=1)
    assert abs(ch.composition_mass(oac) - ch.composition_mass(base) - 42.010565) < 1e-5
    assert composition_string(oac) == "Hex5HexNAc4NeuAc1OAc1"
    # O-acetyl does not enter the residue table used for residue-difference relations
    assert "OAc" not in ch.RESIDUE_MASS


def test_rfms_oacetyl_mass_matches_observed():
    # DD033 RFMS species observed at 2284.873 Da (DEVLOG 57)
    m = ch.glycan_neutral_mass({"Hex": 5, "HexNAc": 4, "NeuAc": 1, "OAc": 1}, "RFMS")
    assert abs(m - 2284.8728) < 0.001


def test_group_isomeric_accepts_oacetyl():
    groups = group_isomeric([{"Hex": 5, "HexNAc": 4, "NeuAc": 1, "OAc": 2},
                             {"Hex": 5, "HexNAc": 4, "NeuAc": 2}])
    assert len(groups) == 2
