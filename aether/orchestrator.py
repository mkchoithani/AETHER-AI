"""CENTRAL ORCHESTRATOR — plans, routes, runs concurrently, isolates failures.

Three properties it must have, each of which cost something to get:

  1. **It does not run everything.** The planner selects agents from the
     question's intent. A clinical-landscape question does not need the gene
     agent, and a structure question does not need trial lookups.

  2. **Independent work runs together.** Per-target lookups across the literature,
     trials, gene and structure agents are independent, so they run in one pool
     rather than four sequential loops.

  3. **One agent failing loses only that agent's answer.** Exceptions are caught
     per job and recorded as FAILED evidence, never allowed to end the run and
     never silently dropped.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field

from . import (agents, chemistry, crispr, discovery, evidence, gated, gene,
               graph as kg, literature, planner, sources, structure,
               translator, validation)
from .evidence import Grade, Status, new


@dataclass
class Run:
    question: str
    plan: object | None = None
    concept: object | None = None
    targets: list = field(default_factory=list)
    evidence: object | None = None
    records: list = field(default_factory=list)
    trail: dict = field(default_factory=dict)
    gaps: list[str] = field(default_factory=list)
    trace: list[dict] = field(default_factory=list)
    seconds: float = 0.0


def run(question: str, *, shortlist: int = 8, examine: int = 0, deep: int = 3,
        refresh: bool = False, log=lambda *a: None) -> Run:
    t0 = time.time()
    out = Run(question=question)

    force = ("examiner",) if examine else ()
    out.plan = planner.plan(question, n_targets=shortlist, force=force)
    sel = set(out.plan.selected)
    log(f"[plan] {out.plan.explain()}")
    for name, why in sorted(out.plan.skipped.items()):
        log(f"       skip {name}: {why}")
        out.gaps.append(f"The {name} agent did not run: {why}.")

    # ---- wave 1: translator ------------------------------------------------
    t = time.time()
    out.concept = translator.translate(question, refresh=refresh)
    out.trace.append({"agent": "translator", "seconds": round(time.time() - t, 2),
                      "result": out.concept.disease_id})
    log(f"[translator] {out.concept.name} ({out.concept.disease_id})")
    for w in out.concept.warnings:
        log(f"       ! {w}")

    # ---- wave 2: disease ---------------------------------------------------
    t = time.time()
    ranked = agents.disease_agent(out.concept.disease_id,
                                  size=max(60, shortlist), refresh=refresh)
    out.targets = ranked[:out.plan.n_targets]
    out.records.append(_disease_record(out.concept, ranked, out.targets,
                                       round(time.time() - t, 2)))
    out.trace.append({"agent": "disease", "seconds": round(time.time() - t, 2),
                      "result": f"{len(ranked)} targets, {len(out.targets)} shortlisted"})
    log(f"[disease] {len(ranked)} associated, shortlisting {len(out.targets)}")

    # ---- wave 3: everything per-target, concurrently -----------------------
    jobs: dict[tuple, callable] = {}
    for tg in out.targets:
        if "literature" in sel:
            # Full text is fetched only for the targets the deep agents also
            # cover. Reading two open-access articles for all ten targets was
            # the single largest cost in a cold run -- twenty document fetches
            # to enrich rows a reader never expands.
            deep_enough = tg in out.targets[:deep]
            jobs[(tg.symbol, "literature")] = _bind(
                literature.review, tg.symbol, out.concept.name,
                read_full_text=2 if deep_enough else 0, refresh=refresh)
        if "research" in sel:
            jobs[(tg.symbol, "research")] = _bind(
                agents.research_agent, tg.symbol, out.concept.name, refresh=refresh)
        if "structure" in sel:
            jobs[(tg.symbol, "structure")] = _bind(
                structure.structure_for, tg.uniprot, refresh=refresh)
    for tg in out.targets[:deep]:
        if "gene" in sel:
            jobs[(tg.symbol, "gene")] = _bind(
                gene.profile, tg.symbol, tg.uniprot, refresh=refresh)
        if "crispr" in sel:
            jobs[(tg.symbol, "crispr")] = _bind(
                crispr.perturbation_evidence, tg.symbol, out.concept.name,
                refresh=refresh)
    # Chemistry is the most expensive per-target agent (it characterises real
    # compounds), so it runs on fewer targets than the cheap lookups do.
    for tg in out.targets[:max(1, deep - 1)]:
        if "chemistry" in sel:
            jobs[(tg.symbol, "chemistry")] = _bind(
                chemistry.landscape, tg.symbol, tg.ensembl_id, refresh=refresh)

    if jobs:
        t = time.time()
        log(f"[agents] {len(jobs)} lookups across {len(out.targets)} targets, concurrently")
        results = planner.run_concurrently(jobs)
        by_symbol = {tg.symbol: tg for tg in out.targets}
        for (symbol, kind), res in results.items():
            tg = by_symbol[symbol]
            if isinstance(res, Exception):
                rec = new(kind, f"{kind} for {symbol}").fail(
                    f"{type(res).__name__}: {res}")
                out.records.append(rec)
                log(f"       ! {symbol} {kind}: {type(res).__name__}")
                continue
            if kind == "literature":
                tg.papers = res.to_dict(); tg.literature = _lit_compat(res)
                out.records.append(res)
            elif kind == "gene":
                tg.gene = res.to_dict(); out.records.append(res)
            elif kind == "crispr":
                tg.crispr = res.to_dict(); out.records.append(res)
            elif kind == "chemistry":
                tg.chemistry = res.to_dict(); out.records.append(res)
            elif kind == "research":
                tg.research = res
            elif kind == "structure":
                tg.structure = res
        out.trace.append({"agent": "per-target", "seconds": round(time.time() - t, 2),
                          "result": f"{len(jobs)} lookups"})
        log(f"[agents] done in {time.time() - t:.1f}s")

    # ---- chemistry examiner, only when asked -------------------------------
    if examine:
        log(f"[examiner] top {examine}")
        for tg in out.targets[:examine]:
            tg.tractability = discovery.examine(tg.symbol, tg.uniprot, refresh=refresh)
            log(f"       {tg.tractability.line()}")

    # ---- validation + trail -------------------------------------------------
    out.evidence = validation.validate(out.targets, out.concept)
    out.trail = evidence.summarise(out.records)
    out.graph = kg.build(out)
    for g in gated.status():
        if not g["available"]:
            out.gaps.append(f"{g['tool']} was not run: {g['blocker']}")
    out.seconds = round(time.time() - t0, 1)
    log(f"[done] {out.seconds}s — {out.trail['records']} evidence records, "
        f"{len(out.trail['failed'])} failed")
    return out


def _bind(fn, *a, **kw):
    return lambda: fn(*a, **kw)


def _lit_compat(rec) -> dict:
    """Keep the shape the existing UI table reads."""
    v = rec.value or {}
    if not rec.usable:
        return {"ok": False, "error": rec.summary, "papers": None}
    years = [p["year"] for p in v.get("papers", []) if p.get("year")]
    recent = sum(1 for y in years if y >= 2023)
    return {"ok": True, "papers": v.get("hit_count"), "papers_since_2023": recent,
            "pmids": [p["pmid"] for p in v.get("papers", [])[:5] if p.get("pmid")]}


def _disease_record(concept, ranked, shortlisted, seconds):
    """The disease agent predates the evidence schema; give it a record too."""
    rec = new("disease-intelligence",
              f"which targets are associated with {concept.name}?",
              grade=Grade.AGGREGATED, status=Status.OK)
    rec.value = {"n_associated": len(ranked),
                 "shortlisted": [t.symbol for t in shortlisted]}
    rec.summary = (f"{len(ranked)} targets are associated with {concept.name}; "
                   f"the top {len(shortlisted)} by blind score were taken forward.")
    rec.sources.append(evidence.Source(
        db="Open Targets", identifier=concept.disease_id,
        url=f"https://platform.opentargets.org/disease/{concept.disease_id}",
        title=concept.name))
    rec.uncertainty = (
        "An association score is an aggregation over other people's published "
        "evidence, not a measurement. The blind score additionally removes every "
        "channel that exists only because a drug already exists.")
    rec.limitations.append("Ranking can only surface associations somebody has "
                           "already published; it cannot discover a novel target.")
    rec.seconds = seconds
    return rec


def report(out: Run) -> str:
    from .explain import report as _r
    return _r(out)
