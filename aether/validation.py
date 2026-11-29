"""EVIDENCE & VALIDATION — how much of the ranking is circular, and how sure we are.

This stage exists because every other stage reports a number and none of them
reports its own reliability. It answers three questions about a finished run:

  1. How much of the apparent signal came from drugs that already exist?
  2. Which targets are genuinely unexplored, and which are already in trials?
  3. What did we fail to look up, and is anything below load-bearing on it?
"""
from __future__ import annotations

from dataclasses import dataclass, field


@dataclass
class Evidence:
    circularity: float = 0.0
    n_novel: int = 0
    n_in_trials: int = 0
    failures: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    @property
    def usable(self) -> bool:
        return not any("disease agent" in f for f in self.failures)


def validate(targets, concept) -> Evidence:
    ev = Evidence()
    if not targets:
        ev.failures.append("disease agent returned no targets")
        return ev

    # 1. circularity: how far the published ranking and the blind ranking disagree
    pub = [t.symbol for t in sorted(targets, key=lambda x: x.published_score, reverse=True)]
    blind = [t.symbol for t in sorted(targets, key=lambda x: x.blind_score, reverse=True)]
    k = min(10, len(targets))
    overlap = len(set(pub[:k]) & set(blind[:k]))
    ev.circularity = round(1 - overlap / k, 3)
    if ev.circularity >= 0.4:
        ev.notes.append(
            f"{int(ev.circularity * 100)}% of the published top {k} drops out once "
            f"drug-derived evidence is removed. The published ranking is substantially "
            f"a list of targets that already have drugs.")
    elif ev.circularity == 0.0:
        ev.notes.append(
            f"the two rankings agree on the top {k}, so for this disease the "
            f"published score is not being carried by existing drugs.")

    ev.n_novel = sum(1 for t in targets if t.novel)
    ev.n_in_trials = sum(1 for t in targets
                         if (t.research or {}).get("trials") not in (None, 0))

    for t in targets:
        if t.literature and not t.literature.get("ok", True):
            ev.failures.append(f"literature lookup failed for {t.symbol}")
        if t.research and not t.research.get("ok", True):
            ev.failures.append(f"trials lookup failed for {t.symbol}")

    for w in concept.warnings:
        ev.notes.append(w)
    return ev
