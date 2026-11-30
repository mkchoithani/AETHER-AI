"""ADMET, retrosynthesis, generative and knowledge-graph tests. All offline."""
from __future__ import annotations

import sys
from pathlib import Path
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from aether import admet, generative, graph, molecule, retrosynthesis   # noqa: E402
from aether.evidence import Evidence, Grade, Source, Status, new        # noqa: E402

RDKIT = pytest.mark.skipif(not molecule.available()[0], reason="RDKit not installed")
ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
CATECHOL = "Oc1ccccc1O"


# ---------------------------------------------------------------- ADMET --

@RDKIT
def test_admet_never_claims_safety():
    """No AFFIRMATIVE safety claim, which is not the same as no mention of safety.

    A first version banned the substring "is safe" and failed on the agent's own
    disclaimer -- "none of it establishes that a compound is safe". Banning the
    words rather than the claim would have forced the honest sentence out of the
    output to make a test pass, which is the wrong way round.
    """
    import re
    ev = admet.assess(ASPIRIN, name="aspirin")
    text = (ev.summary + " " + ev.uncertainty + " "
            + " ".join(ev.limitations)).lower()
    # an affirmative claim: "is safe" NOT preceded by a negation
    claims = re.findall(r"(?<!not )(?<!never )(?<!n't )"
                        r"\b(?:is|are|appears? to be|seems? to be)\s+"
                        r"(?:safe|non-?toxic|well[- ]tolerated)\b", text)
    allowed = ("establishes that a compound is safe",)   # the disclaimer itself
    for c in claims:
        assert any(a in text for a in allowed), f"affirmative safety claim: {c!r}"
    assert "none of it establishes that a compound is safe" in text
    assert ev.grade is Grade.PREDICTED


@RDKIT
def test_an_approved_drug_still_matches_an_alert():
    """Aspirin matches BRENK. If alerts were verdicts, aspirin would be rejected."""
    ev = admet.assess(ASPIRIN, name="aspirin")
    assert ev.value["n_alerts"] >= 1
    assert ev.status is Status.OK           # flagged is not failed
    assert any("never a reason to reject" in l for l in ev.limitations)


@RDKIT
def test_a_known_pains_compound_is_caught():
    ev = admet.assess(CATECHOL, name="catechol")
    assert "PAINS" in ev.value["alerts"]


@RDKIT
def test_the_platforms_own_measured_admet_result_is_carried():
    """logD passed and solubility failed here; both travel with the agent."""
    ev = admet.assess(ASPIRIN)
    m = ev.value["measured_on_this_platform"]
    assert m["logd"]["verdict"] == "passed"
    assert m["solubility"]["verdict"] == "failed"


# -------------------------------------------------------- retrosynthesis --

@RDKIT
def test_retrosynthesis_emits_no_operational_instructions():
    """The scope boundary, enforced rather than trusted."""
    ev = retrosynthesis.feasibility(ASPIRIN, name="aspirin", with_literature=False)
    blob = (ev.summary + ev.uncertainty + " ".join(ev.limitations)
            + str(ev.value)).lower()
    for banned in ("reflux", "stir for", "add dropwise", "equiv", "mmol",
                   "degrees c", "°c", "overnight", "quench"):
        assert banned not in blob, f"reads like a protocol: {banned}"
    assert "no synthetic route is proposed" in " ".join(ev.limitations).lower()


@RDKIT
def test_difficulty_bands_order_correctly():
    easy = retrosynthesis.feasibility(ASPIRIN, with_literature=False)
    hard = retrosynthesis.feasibility(
        "C[C@]12CC[C@H]3[C@@H](CCCC34CCC4)[C@@H]1CC[C@H]2O", with_literature=False)
    assert easy.value["sa_score"] < hard.value["sa_score"]
    assert easy.value["difficulty"] == "routine"


# ------------------------------------------------------------ generative --

@RDKIT
def test_generated_molecules_are_graded_hypothesis():
    ev = generative.analogue_baseline(ASPIRIN, n=4)
    assert ev.grade is Grade.HYPOTHESIS
    assert not ev.trustworthy_as_fact
    assert any("parked incomplete" in l for l in ev.limitations)


@RDKIT
def test_the_baseline_never_returns_the_input_unchanged():
    ev = generative.analogue_baseline(ASPIRIN, n=5)
    from rdkit import Chem
    parent = Chem.MolToSmiles(Chem.MolFromSmiles(ASPIRIN))
    assert all(a["smiles"] != parent for a in ev.value["analogues"])


def test_no_generative_backend_claims_to_be_installed():
    for b in generative.backends():
        assert b["available"] is False
        assert len(b["status"]) > 20


# --------------------------------------------------------------- graph ---

def _ev(grade=Grade.PUBLISHED, status=Status.OK):
    e = new("agent", "q", grade=grade, status=status)
    e.sources.append(Source("Open Targets", "X1", "http://x"))
    return e


def test_an_edge_without_provenance_is_refused():
    g = graph.KnowledgeGraph()
    g.add("disease", "D1", "a disease")
    g.add("target", "T1", "a target")
    assert g.connect("T1", "D1", "associated_with", _ev(grade=Grade.UNKNOWN)) is False
    assert g.connect("T1", "D1", "associated_with",
                     _ev(status=Status.FAILED)) is False
    assert g.edges == []
    assert len(g.rejected) == 2


def test_a_graded_edge_is_accepted_and_keeps_its_sources():
    g = graph.KnowledgeGraph()
    g.add("disease", "D1"); g.add("target", "T1")
    assert g.connect("T1", "D1", "associated_with", _ev()) is True
    e = g.edges[0]
    assert e.grade == "published" and e.sources[0]["db"] == "Open Targets"


def test_one_protein_under_three_identifiers_is_one_node():
    """TYK2 / ENSG00000105397 / P29597 are the same thing.

    The brief warns about duplicate entities and it is a real failure: three
    agents naming one protein three ways silently triples it.
    """
    g = graph.KnowledgeGraph()
    g.add("target", "TYK2", "TYK2", ensembl="ENSG00000105397")
    g.add("gene", "ENSG00000105397", "TYK2 gene", uniprot="P29597")
    g.add("protein", "P29597", "TYK2 protein")
    assert len(g.nodes) == 1
    assert g.resolve("P29597") is g.resolve("TYK2")


def test_provenance_is_queryable_per_entity():
    g = graph.KnowledgeGraph()
    g.add("disease", "D1", "a disease"); g.add("target", "T1", "a target")
    g.connect("T1", "D1", "associated_with", _ev())
    p = g.provenance("T1")
    assert p and p[0]["grade"] == "published" and p[0]["sources"]


def test_graph_summary_counts_rejections():
    g = graph.KnowledgeGraph()
    g.add("disease", "D1"); g.add("target", "T1")
    g.connect("T1", "D1", "r", _ev(grade=Grade.UNKNOWN))
    assert g.summary()["rejected_edges"] == 1
