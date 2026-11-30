"""Molecular intelligence tests. Offline except where marked."""
from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from aether import molecule                              # noqa: E402
from aether.evidence import Grade, Status                 # noqa: E402

LIVE = pytest.mark.skipif(os.environ.get("AETHER_LIVE") != "1",
                          reason="needs network; set AETHER_LIVE=1")
RDKIT = pytest.mark.skipif(not molecule.available()[0], reason="RDKit not installed")


@RDKIT
def test_computed_properties_are_never_graded_as_measured():
    """A computed cLogP is a model of lipophilicity, not a measurement."""
    ev = molecule.describe("CC(=O)Oc1ccccc1C(=O)O")       # aspirin
    assert ev.grade is Grade.PREDICTED
    assert ev.grade is not Grade.MEASURED
    assert "COMPUTED" in ev.uncertainty


@RDKIT
def test_known_values_are_right():
    ev = molecule.describe("CC(=O)Oc1ccccc1C(=O)O")
    c = ev.value["computed"]
    assert c["formula"] == "C9H8O4"
    assert 180.0 < c["mw"] < 180.3
    assert c["aromatic_rings"] == 1 and c["rings"] == 1
    assert c["hbd"] == 1


@RDKIT
def test_stereochemistry_survives_the_round_trip():
    """PubChem's ConnectivitySMILES strips stereocentres.

    Taking that field would have reported zero stereocentres for every chiral
    drug — a wrong number about a real molecule, not a missing one.
    """
    chiral = "CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O"
    assert molecule.describe(chiral).value["computed"]["stereocentres"] == 2
    flat = chiral.replace("[C@@H]", "C")
    assert molecule.describe(flat).value["computed"]["stereocentres"] == 2  # unassigned still counted


@RDKIT
def test_an_unparseable_smiles_fails_rather_than_returning_zeros():
    ev = molecule.describe("###not a molecule")
    assert ev.status is Status.FAILED
    assert ev.value is None            # no half-filled descriptor block


@RDKIT
def test_lipinski_breaches_are_counted_never_used_to_reject():
    """Atorvastatin is marketed and breaches two of the four thresholds."""
    atorva = ("CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)"
              "C[C@@H](O)CC(=O)O")
    ev = molecule.describe(atorva)
    assert set(ev.value["lipinski_breaches"]) == {"mw", "clogp"}
    assert ev.status is Status.OK          # breaching is not failing
    assert any("never used to reject" in l for l in ev.limitations)


@RDKIT
def test_similarity_is_symmetric_and_bounded():
    a, b = "CCO", "CCCO"
    s = molecule.similarity(a, b)
    assert 0.0 <= s <= 1.0
    assert s == molecule.similarity(b, a)
    assert molecule.similarity(a, a) == 1.0
    assert molecule.similarity(a, "###") is None


@RDKIT
def test_nothing_to_characterise_is_empty_not_failed():
    ev = molecule.describe()
    assert ev.status is Status.EMPTY


@LIVE
@RDKIT
def test_live_a_named_compound_resolves_and_is_cross_checked():
    ev = molecule.describe(name="atorvastatin")
    assert ev.usable
    assert ev.value["pubchem"]["cid"]
    assert ev.value["computed"]["stereocentres"] == 2, \
        "stereochemistry was lost between PubChem and RDKit"
    assert any(s.db == "PubChem" for s in ev.sources)


@LIVE
def test_live_an_unknown_compound_name_is_empty_not_failed():
    ev = molecule.describe(name="notarealcompoundxyz123")
    assert ev.status is Status.EMPTY
