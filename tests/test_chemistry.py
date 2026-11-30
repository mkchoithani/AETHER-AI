"""Chemistry landscape and salt-handling tests."""
from __future__ import annotations

import os, sys
from pathlib import Path
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from aether import chemistry, molecule, planner        # noqa: E402
from aether.planner import Intent                       # noqa: E402

LIVE = pytest.mark.skipif(os.environ.get("AETHER_LIVE") != "1", reason="needs network")
RDKIT = pytest.mark.skipif(not molecule.available()[0], reason="RDKit not installed")


@pytest.mark.parametrize("name,expect", [
    ("tofacitinib citrate", "citrate"),
    ("filgotinib maleate", "maleate"),
    ("upadacitinib hemihydrate", "hemihydrate"),
    ("tofacitinib", None),
    ("aspirin", None),
])
def test_salt_formers_are_recognised(name, expect):
    assert molecule.salt_form(name) == expect


@RDKIT
def test_a_salt_is_characterised_as_its_parent():
    """"tofacitinib citrate" is 504 Da; tofacitinib is 312.

    Averaging salts and free bases across a target's compounds produces a
    chemical-space summary that describes neither molecule.
    """
    salt = "CC1CCN(CC1N(C)c1ncnc2[nH]ccc12)C(=O)CC#N.OC(=O)CC(O)(CC(=O)O)C(=O)O"
    ev = molecule.describe(salt, name="tofacitinib citrate")
    assert ev.usable
    assert ev.value["salt_stripped"] is True
    assert 312.0 < ev.value["computed"]["mw"] < 312.5
    assert any("salt" in l.lower() for l in ev.limitations)


@RDKIT
def test_a_single_fragment_molecule_is_untouched():
    ev = molecule.describe("CC(=O)Oc1ccccc1C(=O)O", name="aspirin")
    assert "salt_stripped" not in ev.value
    assert 180.0 < ev.value["computed"]["mw"] < 180.3


@RDKIT
def test_fragment_sanitisation_keeps_ring_descriptors_working():
    """Unsanitised fragments have no ring info and every ring descriptor raises."""
    salt = "c1ccccc1C(=O)O.[Na+]"
    ev = molecule.describe(salt, name="sodium benzoate")
    assert ev.usable, ev.summary
    assert ev.value["computed"]["aromatic_rings"] == 1


def test_a_chemistry_question_routes_to_the_chemistry_agent():
    for q in ("what compounds hit TYK2?", "is this target druggable?",
              "what chemistry works for psoriasis?"):
        p = planner.plan(q)
        assert p.intent is Intent.CHEMISTRY, q
        assert "chemistry" in p.selected


def test_chemistry_runs_for_discovery_and_overview_too():
    for q in ("find a new treatment for psoriasis", "psoriasis"):
        assert "chemistry" in planner.plan(q).selected


def test_strong_evidence_buckets_are_a_closed_set():
    assert "Approved Drug" in chemistry.STRONG_EVIDENCE
    assert "Druggable Family" not in chemistry.STRONG_EVIDENCE, \
        "a predicted family is not the same as a compound that exists"


@LIVE
def test_live_a_precedented_target_reports_its_approved_drugs():
    ev = chemistry.landscape("TYK2", "ENSG00000105397", characterise=2)
    assert ev.usable
    assert "SM" in ev.value["precedented"]
    assert any(d["phase_rank"] >= 4 for d in ev.value["drugs"])
    assert any("precedented, which is the opposite of novel" in l
               for l in ev.limitations)
