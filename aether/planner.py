"""WORKFLOW PLANNER — decides which agents a question actually needs.

The brief is explicit that a fixed sequence running regardless of the question
is the wrong design, and it is right for a reason that is easy to miss: the
stages are not equally cheap or equally harmless. The chemistry examiner costs a
minute per target. The literature agent makes a network call per target. Running
all of them for "what does TYK2 do?" wastes the user's time and other people's
rate limits to answer a question nobody asked.

So: classify intent, select agents, resolve dependencies, run independent work
concurrently, and record what was skipped and why. A skipped stage is reported,
never silently absent — that distinction is the same one `evidence.Status` makes.
"""
from __future__ import annotations

import re
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from enum import Enum


class Intent(str, Enum):
    TARGET_DISCOVERY = "target_discovery"   # "find a treatment for X"
    GENE_QUESTION = "gene_question"         # "what does TYK2 do?"
    CLINICAL_LANDSCAPE = "clinical_landscape"  # "what is in trials for X?"
    LITERATURE_REVIEW = "literature_review"  # "what is published on X and Y?"
    STRUCTURE = "structure"                 # "what does X look like?"
    CRISPR = "crispr"                       # "how would CRISPR validate X?"
    CHEMISTRY = "chemistry"                 # "what compounds hit X?"
    # The default, and NOT a failure to understand. A researcher typing a bare
    # disease name wants the broad survey; calling that "unknown" told them the
    # platform had not understood a question it had answered perfectly well.
    OVERVIEW = "overview"


# Ordered: the first pattern that matches wins, so narrow intents are listed
# before the broad default.
PATTERNS: list[tuple[Intent, re.Pattern]] = [
    (Intent.CRISPR, re.compile(
        r"\b(crispr|cas9|cas12|guide rna|sgrna|knock[- ]?out|knock[- ]?down|"
        r"base edit|prime edit|gene[- ]edit)\w*", re.I)),
    (Intent.CHEMISTRY, re.compile(
        r"\b(compound|molecule|chemistry|chemical|inhibitor|ligand|drugged|"
        r"druggable|tractab|smiles|scaffold|medicinal chem)\w*", re.I)),
    (Intent.STRUCTURE, re.compile(
        r"\b(structure|fold|conformation|binding site|pocket|domain|alphafold|"
        r"3d model)\b", re.I)),
    (Intent.CLINICAL_LANDSCAPE, re.compile(
        r"\b(trial|trials|clinical|phase (?:i{1,3}|[123])|in development|"
        r"competitive landscape|who else is|approved drug)\w*", re.I)),
    (Intent.LITERATURE_REVIEW, re.compile(
        r"\b(literature|papers?|published|publications?|evidence for|"
        r"what is known|review)\b", re.I)),
    (Intent.GENE_QUESTION, re.compile(
        r"^\s*(what|which|tell me|describe|explain)\b.{0,40}\b(gene|protein|"
        r"does|is)\b.*\b([A-Z0-9]{2,8})\b")),
    (Intent.TARGET_DISCOVERY, re.compile(
        r"\b(treat|treatment|therapy|drug|target|cure|medicine|inhibitor|"
        r"therapeutic)\w*", re.I)),
]


@dataclass
class AgentSpec:
    """What an agent needs, what it costs, and which intents want it."""
    name: str
    needs: tuple[str, ...] = ()          # other agents that must run first
    per_target: bool = False             # runs once per shortlisted target
    seconds_each: float = 1.0            # rough cost, for the plan's estimate
    network: bool = True
    wanted_by: tuple[Intent, ...] = ()
    optional: bool = False               # may be absent without failing the run

    def wanted(self, intent: Intent) -> bool:
        return intent in self.wanted_by


ALL = (Intent.TARGET_DISCOVERY, Intent.GENE_QUESTION, Intent.CLINICAL_LANDSCAPE,
       Intent.LITERATURE_REVIEW, Intent.STRUCTURE, Intent.CRISPR,
       Intent.CHEMISTRY, Intent.OVERVIEW)

REGISTRY: dict[str, AgentSpec] = {
    s.name: s for s in [
        AgentSpec("translator", seconds_each=1.0, wanted_by=ALL),
        AgentSpec("disease", needs=("translator",), seconds_each=2.0, wanted_by=ALL),
        AgentSpec("gene", needs=("disease",), per_target=True, seconds_each=1.0,
                  wanted_by=(Intent.TARGET_DISCOVERY, Intent.GENE_QUESTION,
                             Intent.CRISPR, Intent.STRUCTURE, Intent.OVERVIEW)),
        AgentSpec("literature", needs=("disease",), per_target=True, seconds_each=3.0,
                  wanted_by=(Intent.TARGET_DISCOVERY, Intent.LITERATURE_REVIEW,
                             Intent.GENE_QUESTION, Intent.CRISPR, Intent.OVERVIEW)),
        AgentSpec("research", needs=("disease",), per_target=True, seconds_each=1.5,
                  wanted_by=(Intent.TARGET_DISCOVERY, Intent.CLINICAL_LANDSCAPE,
                             Intent.OVERVIEW)),
        AgentSpec("structure", needs=("disease",), per_target=True, seconds_each=1.0,
                  wanted_by=(Intent.TARGET_DISCOVERY, Intent.STRUCTURE, Intent.OVERVIEW)),
        AgentSpec("crispr", needs=("disease",), per_target=True, seconds_each=3.0,
                  wanted_by=(Intent.CRISPR,)),
        AgentSpec("chemistry", needs=("disease",), per_target=True, seconds_each=4.0,
                  wanted_by=(Intent.CHEMISTRY, Intent.TARGET_DISCOVERY,
                             Intent.OVERVIEW)),
        AgentSpec("examiner", needs=("disease",), per_target=True, seconds_each=50.0,
                  wanted_by=(), optional=True),   # never automatic: a minute per target
        AgentSpec("validation", needs=("disease",), seconds_each=0.1, network=False,
                  wanted_by=ALL),
        AgentSpec("explanation", needs=("validation",), seconds_each=0.1, network=False,
                  wanted_by=ALL),
    ]
}


@dataclass
class Plan:
    question: str
    intent: Intent
    selected: list[str]
    skipped: dict[str, str]              # agent -> why
    n_targets: int
    estimate_seconds: float
    stages: list[list[str]] = field(default_factory=list)   # concurrency waves

    def explain(self) -> str:
        kind = ("broad overview" if self.intent is Intent.OVERVIEW
                else self.intent.value.replace('_', ' '))
        return (f"Read as a {kind} question. "
                f"Running {len(self.selected)} agents over {self.n_targets} targets; "
                f"skipping {len(self.skipped)}. Estimated {self.estimate_seconds:.0f}s.")


def classify(question: str) -> Intent:
    for intent, pat in PATTERNS:
        if pat.search(question):
            return intent
    return Intent.OVERVIEW


def plan(question: str, *, n_targets: int = 8, force: tuple[str, ...] = (),
         intent: Intent | None = None) -> Plan:
    """Choose agents for this question and order them into concurrency waves."""
    intent = intent or classify(question)

    # A gene question does not need eight targets; a discovery question does.
    if intent is Intent.GENE_QUESTION:
        n_targets = min(n_targets, 3)
    elif intent is Intent.STRUCTURE:
        n_targets = min(n_targets, 5)

    selected, skipped = [], {}
    for name, spec in REGISTRY.items():
        if name in force:
            selected.append(name)
        elif spec.wanted(intent):
            selected.append(name)
        else:
            skipped[name] = (
                "costs about a minute per target, so it runs only when asked"
                if name == "examiner" else
                f"not needed for a {intent.value.replace('_', ' ')} question")

    # pull in dependencies of anything selected
    changed = True
    while changed:
        changed = False
        for name in list(selected):
            for dep in REGISTRY[name].needs:
                if dep not in selected:
                    selected.append(dep)
                    skipped.pop(dep, None)
                    changed = True

    stages = _topological_waves(selected)
    est = sum(REGISTRY[n].seconds_each * (n_targets if REGISTRY[n].per_target else 1)
              for n in selected)
    # independent agents in a wave run together, so the estimate is the wave max
    est_concurrent = sum(
        max(REGISTRY[n].seconds_each * (n_targets if REGISTRY[n].per_target else 1)
            for n in wave) for wave in stages) if stages else est
    return Plan(question=question, intent=intent, selected=selected, skipped=skipped,
                n_targets=n_targets, estimate_seconds=round(est_concurrent, 1),
                stages=stages)


def _topological_waves(names: list[str]) -> list[list[str]]:
    """Group agents into waves; everything in a wave can run concurrently."""
    remaining = set(names)
    done: set[str] = set()
    waves: list[list[str]] = []
    while remaining:
        wave = sorted(n for n in remaining
                      if all(d in done or d not in names for d in REGISTRY[n].needs))
        if not wave:          # a cycle would hang the run; fail loudly instead
            raise ValueError(f"circular agent dependency among {sorted(remaining)}")
        waves.append(wave)
        done |= set(wave)
        remaining -= set(wave)
    return waves


def run_concurrently(jobs: dict[str, callable], max_workers: int = 6) -> dict:
    """Run independent per-target work in parallel, isolating failures.

    One agent raising must not lose the others' results, so exceptions are
    captured per job and returned rather than propagated.
    """
    out: dict[str, object] = {}
    if not jobs:
        return out
    with ThreadPoolExecutor(max_workers=min(max_workers, len(jobs))) as pool:
        futures = {pool.submit(fn): key for key, fn in jobs.items()}
        for fut in as_completed(futures):
            key = futures[fut]
            try:
                out[key] = fut.result()
            except Exception as exc:                 # noqa: BLE001 - surfaced, not hidden
                out[key] = exc
    return out
