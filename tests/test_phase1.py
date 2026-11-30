"""Phase 1 tests. Each one pins a way the platform could mislead silently.

Offline by default: the three that need a live API are marked and skipped
unless AETHER_LIVE=1, so the suite stays runnable without a network.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from aether import gene, literature          # noqa: E402
from aether.evidence import (Evidence, Grade, Source, Status,  # noqa: E402
                             new, summarise)

LIVE = pytest.mark.skipif(os.environ.get("AETHER_LIVE") != "1",
                          reason="needs network; set AETHER_LIVE=1")


# ---------------------------------------------------------------- evidence --

def test_a_failed_record_never_keeps_a_value():
    """The single most dangerous bug this platform could have.

    A half-filled value behind a failed status renders as a finding. If an agent
    sets a value, then the lookup fails, the value must go — otherwise a report
    shows a number that came from nowhere.
    """
    e = new("x", "q")
    e.value = {"targets": ["BRCA1"]}
    e.grade = Grade.PUBLISHED
    e.fail("Europe PMC returned 503")
    assert e.value is None
    assert e.status is Status.FAILED
    assert e.grade is Grade.UNKNOWN
    assert not e.usable and not e.trustworthy_as_fact


def test_empty_and_failed_are_different_things():
    """'Looked, found nothing' is a finding. 'Could not look' is not."""
    found_nothing = new("x", "q").empty("no publication mentions this pair")
    could_not_look = new("x", "q").fail("the server timed out")
    assert found_nothing.status is Status.EMPTY
    assert could_not_look.status is Status.FAILED
    assert found_nothing.status != could_not_look.status
    # and only the failure shows up as a failure in the run summary
    s = summarise([found_nothing, could_not_look])
    assert len(s["failed"]) == 1
    assert "timed out" in s["failed"][0]["why"]


def test_only_experimental_grades_may_be_stated_as_fact():
    for g in (Grade.MEASURED, Grade.PUBLISHED):
        assert new("x", "q", grade=g).trustworthy_as_fact
    for g in (Grade.AGGREGATED, Grade.PREDICTED, Grade.HYPOTHESIS, Grade.UNKNOWN):
        assert not new("x", "q", grade=g).trustworthy_as_fact, g


def test_the_run_summary_separates_prediction_from_measurement():
    recs = [new("a", "q", grade=Grade.MEASURED), new("b", "q", grade=Grade.PUBLISHED),
            new("c", "q", grade=Grade.PREDICTED), new("d", "q", grade=Grade.HYPOTHESIS)]
    s = summarise(recs)
    assert s["experimental"] == 2
    assert s["predicted_or_weaker"] == 2


# -------------------------------------------------------------- gene agent --

def test_a_pseudokinase_is_not_reported_as_a_kinase_target():
    """CARD14 broke this in development and the bug is worth keeping pinned.

    CARD14 is a MAGUK scaffold. Its guanylate-kinase-like domain is
    catalytically dead. A substring match on "kinase" called it a precedented
    kinase target, which is a wrong druggability claim attached to a real gene —
    worse than saying nothing, because it is specific and confident.
    """
    card14 = {"domains": ["CARD", "PDZ", "Guanylate kinase-like"],
              "protein_name": "Caspase recruitment domain-containing protein 14"}
    note = gene.tractability_note(card14)
    assert "Not a kinase target" in note
    assert "precedent for small-molecule inhibition" not in note

    tyk2 = {"domains": ["FERM", "SH2; atypical", "Protein kinase 1", "Protein kinase 2"],
            "protein_name": "Non-receptor tyrosine-protein kinase TYK2"}
    assert "Catalytic kinase domain present" in gene.tractability_note(tyk2)


def test_every_named_pseudokinase_pattern_is_excluded():
    for d in gene.PSEUDOKINASE_DOMAINS:
        assert not gene._has_real_kinase_domain([f"Some {d} domain"], "")


def test_subcellular_locations_are_not_repeated():
    """UniProt lists a location once per isoform; the raw list said
    "Cytoplasm, Cytoskeleton, Cytoplasm"."""
    entry = {"comments": [{"commentType": "SUBCELLULAR LOCATION",
             "subcellularLocations": [{"location": {"value": "Cytoplasm"}},
                                      {"location": {"value": "Cytoskeleton"}},
                                      {"location": {"value": "Cytoplasm"}}]}]}
    assert gene._locations(entry) == ["Cytoplasm", "Cytoskeleton"]


def test_a_missing_function_is_a_gap_not_an_invention():
    """No curated FUNCTION comment must produce None, never a generated sentence."""
    text, experimental = gene._function_text({"comments": []})
    assert text == "" and experimental is False


def test_experimental_function_is_distinguished_from_inferred():
    exp = {"comments": [{"commentType": "FUNCTION", "texts": [
        {"value": "Phosphorylates STAT proteins.",
         "evidences": [{"evidenceCode": "ECO:0000269"}]}]}]}
    inf = {"comments": [{"commentType": "FUNCTION", "texts": [
        {"value": "Probably phosphorylates things.",
         "evidences": [{"evidenceCode": "ECO:0000250"}]}]}]}
    assert gene._function_text(exp)[1] is True
    assert gene._function_text(inf)[1] is False


# -------------------------------------------------------- literature agent --

def test_a_citation_is_only_ever_built_from_api_fields():
    """No title, DOI, year or author may be synthesised."""
    rec = {"title": "TYK2 inhibition in psoriasis.", "authorString": "Smith J, Lee K.",
           "pubYear": "2023", "doi": "10.1000/xyz", "pmid": "12345678",
           "journalInfo": {"journal": {"title": "J Invest Dermatol"}},
           "abstractText": "A randomized controlled trial.", "citedByCount": 42}
    p = literature._paper(rec)
    assert p["title"] == "TYK2 inhibition in psoriasis"     # trailing dot trimmed only
    assert p["doi"] == "10.1000/xyz" and p["pmid"] == "12345678"
    assert p["year"] == 2023 and p["citations"] == 42
    assert p["url"] == "https://doi.org/10.1000/xyz"
    assert p["design"] == "randomised controlled trial"


def test_a_record_with_no_identifiers_gets_no_fabricated_url():
    p = literature._paper({"title": "Untitled", "pubYear": "notayear"})
    assert p["url"] == ""
    assert p["year"] is None


def test_negative_results_are_surfaced_not_buried():
    for phrase in ("no significant", "failed to", "did not improve", "no association"):
        assert any(h in phrase for h in literature.CONTRADICTION_HINTS), phrase


# ------------------------------------------------------------------- live ---

@LIVE
def test_live_gene_profile_is_graded_and_sourced():
    e = gene.profile("TYK2", "P29597")
    assert e.usable and e.value["ensembl_id"] == "ENSG00000105397"
    assert {s.db for s in e.sources} == {"Ensembl", "UniProt"}
    assert e.grade in (Grade.PUBLISHED, Grade.AGGREGATED)


@LIVE
def test_live_unknown_symbol_is_empty_not_failed():
    e = gene.profile("NOTAREALGENE123")
    assert e.status is Status.EMPTY and e.value is None


@LIVE
def test_live_literature_returns_citable_records():
    e = literature.review("TYK2", "psoriasis", limit=5)
    assert e.usable and e.value["hit_count"] > 0
    for p in e.value["papers"]:
        assert p["doi"] or p["pmid"], "a record with no identifier is not citable"
