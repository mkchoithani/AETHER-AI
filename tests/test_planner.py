"""Planner, routing and CRISPR-agent tests. All offline."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from aether import crispr, planner, translator            # noqa: E402
from aether.planner import Intent                          # noqa: E402


# ------------------------------------------------------------------ intent --

@pytest.mark.parametrize("q,expect", [
    ("find a new treatment for psoriasis", Intent.TARGET_DISCOVERY),
    ("what is in clinical trials for psoriasis?", Intent.CLINICAL_LANDSCAPE),
    ("how would CRISPR validate CARD14?", Intent.CRISPR),
    ("what does the TYK2 structure look like?", Intent.STRUCTURE),
    ("what is published on TYK2 and psoriasis?", Intent.LITERATURE_REVIEW),
])
def test_intent_classification(q, expect):
    assert planner.classify(q) is expect


def test_a_bare_disease_name_is_an_overview_not_a_failure():
    """A researcher typing "psoriasis" has asked a perfectly good question.

    It was classified UNKNOWN, and the interface told them the platform had not
    understood a question it had just answered. The default intent is a broad
    survey and is named as one.
    """
    p = planner.plan("psoriasis")
    assert p.intent is Intent.OVERVIEW
    assert "broad overview" in p.explain()
    assert len(p.selected) >= 6          # the default runs the useful breadth


def test_a_plan_does_not_run_every_agent():
    """The brief's central requirement: no fixed sequence regardless of question."""
    clinical = planner.plan("what is in clinical trials for psoriasis?")
    discovery = planner.plan("find a new treatment for psoriasis")
    assert len(clinical.selected) < len(discovery.selected)
    for a in ("gene", "literature", "structure"):
        assert a not in clinical.selected
        assert a in clinical.skipped
    assert "research" in clinical.selected


def test_every_skip_carries_a_reason():
    p = planner.plan("what is in clinical trials for psoriasis?")
    assert p.skipped
    for agent, why in p.skipped.items():
        assert why and len(why) > 10, f"{agent} skipped with no explanation"


def test_the_examiner_is_never_automatic():
    """A minute per target must never be spent without being asked."""
    for q in ("find a new treatment for psoriasis", "what does TYK2 do?",
              "how would CRISPR validate CARD14?"):
        assert "examiner" not in planner.plan(q).selected
    assert "examiner" in planner.plan("find a new treatment for psoriasis",
                                      force=("examiner",)).selected


def test_dependencies_are_pulled_in_even_when_the_intent_skips_them():
    p = planner.plan("what is published on TYK2 and psoriasis?")
    assert "literature" in p.selected
    assert "disease" in p.selected and "translator" in p.selected   # its dependencies


def test_waves_never_run_an_agent_before_its_dependency():
    for q in ("find a new treatment for psoriasis", "how would CRISPR validate X?",
              "what is in clinical trials for psoriasis?"):
        p = planner.plan(q)
        seen: set[str] = set()
        for wave in p.stages:
            for name in wave:
                for dep in planner.REGISTRY[name].needs:
                    if dep in p.selected:
                        assert dep in seen, f"{name} ran before {dep} in {q!r}"
            seen |= set(wave)


def test_a_cycle_is_raised_not_hung():
    original = planner.REGISTRY["gene"].needs
    try:
        planner.REGISTRY["gene"].needs = ("literature",)
        planner.REGISTRY["literature"].needs = ("gene",)
        with pytest.raises(ValueError, match="circular"):
            planner._topological_waves(["gene", "literature"])
    finally:
        planner.REGISTRY["gene"].needs = original
        planner.REGISTRY["literature"].needs = ("disease",)


def test_one_job_failing_does_not_lose_the_others():
    def boom():
        raise RuntimeError("Europe PMC 503")
    results = planner.run_concurrently({"a": lambda: 1, "b": boom, "c": lambda: 3})
    assert results["a"] == 1 and results["c"] == 3
    assert isinstance(results["b"], RuntimeError)


# -------------------------------------------------------------- translator --

@pytest.mark.parametrize("q,expect", [
    ("what is in clinical trials for psoriasis?", "psoriasis"),
    ("clinical trials for ulcerative colitis", "ulcerative colitis"),
    ("find a new treatment for idiopathic pulmonary fibrosis",
     "idiopathic pulmonary fibrosis"),
    ("psoriasis", "psoriasis"),
])
def test_disease_phrase_survives_the_question_around_it(q, expect):
    assert translator.extract_disease_phrase(q) == expect


# ------------------------------------------------------------------ crispr --

def test_biological_activation_is_not_read_as_crispra():
    """"NF-kB pathway activation" is not a CRISPRa experiment.

    The first version matched "activation" anywhere, so every NF-kB review was
    labelled a CRISPR activation study — a specific, confident, wrong claim
    about what experiment a real paper describes.
    """
    assert crispr._modalities_in("nf-kb pathway activation in psoriasis") == []
    assert crispr._modalities_in("t cell activation drives disease") == []
    assert "activation" in crispr._modalities_in("a crispra screen identified")
    assert "activation" in crispr._modalities_in("dcas9-vp64 mediated upregulation")


def test_real_crispr_modalities_are_still_detected():
    assert "knockout" in crispr._modalities_in("crispr/cas9 knockout mice")
    assert "knockdown" in crispr._modalities_in("crispri knockdown of the gene")
    assert "base_editing" in crispr._modalities_in("adenine base editor correction")
    assert "prime_editing" in crispr._modalities_in("prime editing with a pegrna")


def test_the_crispr_agent_refuses_to_be_a_protocol_generator():
    """Scope boundary, pinned. Modality entries explain; they do not instruct."""
    for name, m in crispr.MODALITIES.items():
        text = " ".join(m.values()).lower()
        for banned in ("µl", "ul of", "ng/", "nanograms", "incubate", "transfect with",
                       "protocol:", "step 1", "concentration of"):
            assert banned not in text, f"{name} reads like a protocol: {banned}"
        assert m["caveat"], f"{name} has no stated limitation"
