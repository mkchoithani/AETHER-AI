"""ORCHESTRATOR AGENT — sequences the stages and keeps their failures separate.

Its only real job is refusing to let one stage's silence look like another
stage's finding. Every stage can fail independently; none of them is allowed to
fail quietly.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field

from . import (agents, discovery, evidence, gated, gene, literature,
               sources, structure, translator, validation)


@dataclass
class Run:
    question: str
    concept: object | None = None
    targets: list = field(default_factory=list)
    evidence: object | None = None
    records: list = field(default_factory=list)   # the shared evidence trail
    trail: dict = field(default_factory=dict)     # grade portfolio for the run
    gaps: list[str] = field(default_factory=list)
    seconds: float = 0.0


def run(question: str, *, shortlist: int = 8, examine: int = 0, deep: int = 3,
        refresh: bool = False, log=lambda *a: None) -> Run:
    """One pass of the platform.

    `examine` is the number of targets put through the chemistry examiner, which
    downloads a full activity dataset and fits a model per target. It defaults to
    zero so that an exploratory question stays interactive.
    """
    t0 = time.time()
    out = Run(question=question)

    log("[1/6] biology translator")
    out.concept = translator.translate(question, refresh=refresh)
    log(f"      {question!r} -> {out.concept.name} ({out.concept.disease_id})")
    for w in out.concept.warnings:
        log(f"      ! {w}")

    log("[2/6] disease agent")
    ranked = agents.disease_agent(out.concept.disease_id, size=max(60, shortlist),
                                  refresh=refresh)
    out.targets = ranked[:shortlist]
    log(f"      {len(ranked)} associated targets, shortlisting {len(out.targets)}")

    log("[3/6] literature + research agents")
    for t in out.targets:
        t.literature = agents.literature_agent(t.symbol, out.concept.name, refresh=refresh)
        t.research = agents.research_agent(t.symbol, out.concept.name, refresh=refresh)
        log(f"      {t.symbol:10s} papers {t.literature.get('papers')}  "
            f"trials {t.research.get('trials')}")

    log("[4/6] gene intelligence + deep literature on the top targets")
    for t in out.targets[:deep]:
        g = gene.profile(t.symbol, t.uniprot, refresh=refresh)
        t.gene = g.to_dict()
        out.records.append(g)
        lit = literature.review(t.symbol, out.concept.name, refresh=refresh)
        t.papers = lit.to_dict()
        out.records.append(lit)
        log(f"      {t.symbol:10s} {g.status.value}/{g.grade.value}  "
            f"lit {lit.status.value} ({(lit.value or {}).get('hit_count','?')} hits)")

    log("[5/6] structure")
    for t in out.targets:
        t.structure = structure.structure_for(t.uniprot, refresh=refresh)

    if examine:
        log(f"[5/6] chemistry examiner on the top {examine}")
        for t in out.targets[:examine]:
            t.tractability = discovery.examine(t.symbol, t.uniprot, refresh=refresh)
            log(f"      {t.tractability.line()}")
    else:
        log("[6/6] chemistry examiner skipped (examine=0)")
        out.gaps.append(
            "The chemistry examiner has not run for these targets yet. It is the only "
            "stage grounded in measurement rather than in somebody's published claim, "
            "and it is slow -- about a minute per target, because it downloads every "
            "measured potency value and fits three models. Open a target and press "
            "\"Run the chemistry examiner\", or call this function with examine=N.")

    log("[7/7] evidence & validation")
    out.evidence = validation.validate(out.targets, out.concept)
    out.trail = evidence.summarise(out.records)

    for g in gated.status():
        if not g["available"]:
            out.gaps.append(f"{g['tool']} was not run: {g['blocker']}")

    out.seconds = round(time.time() - t0, 1)
    return out
