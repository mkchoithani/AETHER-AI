"""The shared evidence record every agent produces.

Why this is a module and not a convention: before it existed, each agent
returned its own dict shape and the report layer knew how to read each one. That
works until an agent fails, at which point the difference between "looked and
found nothing" and "could not look" lives in whichever key that agent happened
to use. Those two must never render the same way, so the distinction is typed
here rather than remembered in six places.

The grades are the point. A platform that mixes a measured IC50, a GWAS
association and a language model's guess into one "confidence" number has
destroyed the only information a scientist needs to decide what to trust.
"""
from __future__ import annotations

import time
from dataclasses import asdict, dataclass, field
from enum import Enum


class Grade(str, Enum):
    """What kind of thing a claim is. Ordered strongest to weakest."""
    MEASURED = "measured"            # an experimental value from a primary source
    PUBLISHED = "published"          # a finding asserted in peer-reviewed literature
    AGGREGATED = "aggregated"        # a score computed by a database over other evidence
    PREDICTED = "predicted"          # a model's output, no experiment behind it
    HYPOTHESIS = "hypothesis"        # generated, not checked against anything
    UNKNOWN = "unknown"              # we could not establish it

    @property
    def is_experimental(self) -> bool:
        return self in (Grade.MEASURED, Grade.PUBLISHED)


class Status(str, Enum):
    OK = "ok"
    EMPTY = "empty"          # looked, genuinely nothing there — a finding
    FAILED = "failed"        # could not look — NOT a finding
    SKIPPED = "skipped"      # not run, by design or by gate
    UNAVAILABLE = "unavailable"   # the tool is not installed or not licensed here


@dataclass
class Source:
    """One traceable reference. No source, no claim."""
    db: str                        # "Open Targets", "Europe PMC", "UniProt", ...
    identifier: str                # accession, DOI, PMID, ENSG, ...
    url: str = ""
    title: str = ""
    year: int | None = None
    version: str = ""              # dataset or release version, when the API gives one

    def cite(self) -> str:
        bits = [self.db, self.identifier]
        if self.year:
            bits.append(str(self.year))
        return " · ".join(b for b in bits if b)


@dataclass
class Evidence:
    """One agent's answer to one question, with everything needed to re-check it."""
    agent: str
    question: str
    grade: Grade = Grade.UNKNOWN
    status: Status = Status.OK
    value: object = None
    summary: str = ""
    sources: list[Source] = field(default_factory=list)
    contradictions: list[str] = field(default_factory=list)
    uncertainty: str = ""
    limitations: list[str] = field(default_factory=list)
    model: str = ""                # model/tool identifier, where one produced this
    model_version: str = ""
    retrieved_at: float = field(default_factory=time.time)
    seconds: float = 0.0

    @property
    def usable(self) -> bool:
        return self.status is Status.OK

    @property
    def trustworthy_as_fact(self) -> bool:
        """Only experimental grades may be stated without hedging."""
        return self.usable and self.grade.is_experimental

    def fail(self, why: str) -> "Evidence":
        self.status = Status.FAILED
        self.grade = Grade.UNKNOWN
        self.summary = why
        self.value = None          # never leave a half-filled value behind a failure
        return self

    def empty(self, why: str) -> "Evidence":
        self.status = Status.EMPTY
        self.summary = why
        return self

    def to_dict(self) -> dict:
        d = asdict(self)
        d["grade"] = self.grade.value
        d["status"] = self.status.value
        d["usable"] = self.usable
        return d


def new(agent: str, question: str, **kw) -> Evidence:
    return Evidence(agent=agent, question=question, **kw)


def summarise(records: list[Evidence]) -> dict:
    """Portfolio view of a run: what grade is this dossier actually made of?"""
    by_grade: dict[str, int] = {}
    for r in records:
        if r.usable:
            by_grade[r.grade.value] = by_grade.get(r.grade.value, 0) + 1
    failures = [r for r in records if r.status is Status.FAILED]
    experimental = sum(1 for r in records if r.trustworthy_as_fact)
    return {
        "records": len(records),
        "by_grade": by_grade,
        "experimental": experimental,
        "predicted_or_weaker": sum(v for k, v in by_grade.items()
                                   if k in (Grade.PREDICTED.value, Grade.HYPOTHESIS.value)),
        "failed": [{"agent": r.agent, "question": r.question, "why": r.summary}
                   for r in failures],
        "sources": sorted({s.db for r in records for s in r.sources}),
    }
