"""Structure backend adapter tests. All offline.

These guard the property that makes the adapter layer worth having: a backend
must never appear usable for an input it cannot take, and must never present a
weights licence it has not got.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from aether import backends, structure                    # noqa: E402
from aether.backends import InputKind                      # noqa: E402
from aether.evidence import Grade, Status                  # noqa: E402


def test_every_adapter_declares_what_it_accepts():
    assert backends.REGISTRY, "no adapters registered"
    for key, b in backends.REGISTRY.items():
        assert b.accepts, f"{key} accepts nothing"
        assert all(isinstance(k, InputKind) for k in b.accepts), key


def test_code_and_weights_licences_are_separate_fields():
    """Open code with restricted weights is the normal case in this field.

    One 'licence' field would have collapsed AlphaFold 3 -- CC BY-NC-SA code,
    weights granted only by application -- into a single misleading answer.
    """
    for key, b in backends.REGISTRY.items():
        assert b.code_licence, f"{key} has no code licence"
        assert b.weights_licence, f"{key} has no weights licence"
    af3 = backends.REGISTRY["alphafold3"]
    assert af3.code_licence != af3.weights_licence
    assert "NOT permitted" in af3.commercial_use


def test_a_weights_licence_is_either_verified_or_says_it_is_not():
    """Never a bare guess. Either a named licence with the date it was checked,
    or an explicit statement that nobody checked.

    This test previously asserted that Boltz-2, Chai-1 and Protenix were all
    unverified. They were checked on 2026-11-30 and turned out MORE permissive
    than assumed -- MIT, Apache 2.0 and Apache 2.0, covering weights as well as
    code. The test now enforces the rule rather than the old answer.
    """
    for key, b in backends.REGISTRY.items():
        lic = b.weights_licence.lower()
        verified = "verified" in lic and any(c in b.weights_licence
                                             for c in ("20", "MIT", "Apache", "CC"))
        disclaimed = any(w in lic for w in ("not verified", "not yet evaluated",
                                            "verify separately", "granted by"))
        assert verified or disclaimed, \
            f"{key} states a weights licence with neither a check nor a caveat: " \
            f"{b.weights_licence!r}"


def test_a_permissive_licence_does_not_imply_the_model_is_validated():
    """Licensing and trustworthiness are different questions.

    Boltz-2 is MIT for code and weights, which says nothing about whether its
    output can be believed -- and this project has a published reason to doubt
    one part of it.
    """
    boltz = backends.REGISTRY["boltz2"]
    assert "permitted" in boltz.commercial_use
    caveats = " ".join(boltz.caveats).lower()
    assert "affinity" in caveats and "known-answer" in caveats
    ok, why = boltz.available()
    assert ok is False and "licens" in why.lower()        # blocker is not licensing


def test_alphafold_db_cannot_be_asked_for_a_ligand_complex():
    """AlphaFold 2 predicts single chains. Silently answering a different
    question is the failure this interface exists to prevent."""
    db = backends.REGISTRY["alphafold_db"]
    assert db.supports(InputKind.PROTEIN)
    assert not db.supports(InputKind.PROTEIN_LIGAND)
    assert not db.supports(InputKind.NUCLEIC)


def test_selection_returns_nothing_rather_than_the_wrong_model():
    chosen, considered = backends.select(InputKind.PROTEIN_LIGAND)
    assert chosen is None, f"selected {chosen.name} for an input it cannot take"
    assert considered, "selection must still report what it considered"
    assert all("supports_this_input" in c for c in considered)


def test_a_protein_request_finds_the_one_live_backend():
    chosen, _ = backends.select(InputKind.PROTEIN)
    assert chosen is not None and chosen.key == "alphafold_db"


def test_gated_backends_report_a_blocker_not_a_stub():
    for key in ("alphafold3", "boltz2", "chai1", "protenix", "esmfold"):
        ok, why = backends.REGISTRY[key].available()
        assert ok is False, f"{key} claims to be runnable here"
        assert len(why) > 20, f"{key} gives no usable reason: {why!r}"


def test_boltz2_carries_the_affinity_warning_where_it_will_be_read():
    """The caveat belongs on the adapter, not only in a document."""
    caveats = " ".join(backends.REGISTRY["boltz2"].caveats).lower()
    assert "affinity" in caveats
    assert "known-answer" in caveats or "pose quality" in caveats


def test_a_local_install_flips_availability(tmp_path, monkeypatch):
    monkeypatch.setenv("BOLTZ_DIR", str(tmp_path))
    ok, why = backends.REGISTRY["boltz2"].available()
    assert ok and str(tmp_path) in why


def test_preference_falls_back_rather_than_failing():
    chosen, _ = backends.select(InputKind.PROTEIN, prefer="boltz2")
    assert chosen is not None and chosen.key == "alphafold_db"


def test_capability_matrix_is_serialisable():
    import json
    json.dumps(backends.capability_matrix())


# ------------------------------------------------------- the structure agent

def test_a_predicted_structure_is_never_graded_as_published():
    """There is no experiment behind a model, and the grade must not imply one."""
    ev = structure.as_evidence(None)          # offline path: no accession
    assert ev.grade is not Grade.PUBLISHED
    assert ev.status is Status.EMPTY


def test_no_accession_is_empty_not_failed():
    ev = structure.as_evidence(None)
    assert ev.status is Status.EMPTY and "accession" in ev.summary.lower()


def test_an_unsupported_input_kind_is_empty_with_the_adapters_listed():
    ev = structure.as_evidence("P29597", kind=InputKind.PROTEIN_LIGAND)
    assert ev.status is Status.EMPTY
    assert "no installed backend" in ev.summary
    assert ev.value["backends_considered"]
