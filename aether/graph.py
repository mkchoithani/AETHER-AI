"""UNIFIED SCIENTIFIC KNOWLEDGE GRAPH — entities, edges, and where each came from.

Built from the evidence records a run already produces, which is the only way
it can be trustworthy: an edge exists here because an agent asserted it and
carried a source, so every relationship inherits that agent's grade, its
sources, and the moment it was retrieved.

Two rules make this different from a pile of triples.

**No edge without provenance.** `connect()` refuses an edge whose evidence has
no grade. A graph that cannot say why it believes something is a confident-
looking artefact, and a graph is exactly the shape of thing people stop
questioning.

**No duplicate entities.** The brief warns about this and it is a real failure:
the disease agent calls a target `TYK2`, the gene agent calls it
`ENSG00000105397`, UniProt calls it `P29597`. All three are one node, merged on
any shared identifier, or the graph silently doubles every protein.

Deliberately in-memory and dependency-free. Neo4j is the right answer at a scale
this platform has not reached, and adding a database to hold a few hundred
nodes would be infrastructure standing in for capability.
"""
from __future__ import annotations

import json
import time
from dataclasses import dataclass, field

from .evidence import Evidence, Grade


@dataclass
class Node:
    kind: str                      # disease | target | gene | protein | compound | paper | trial
    key: str                       # the identifier it was first seen under
    label: str = ""
    identifiers: dict = field(default_factory=dict)   # namespace -> id
    attrs: dict = field(default_factory=dict)

    def merge(self, other: "Node") -> None:
        self.identifiers.update(other.identifiers)
        self.attrs.update({k: v for k, v in other.attrs.items() if v is not None})
        if not self.label:
            self.label = other.label


@dataclass
class Edge:
    source: str
    target: str
    relation: str
    grade: str
    agent: str
    sources: list[dict] = field(default_factory=list)
    retrieved_at: float = 0.0
    attrs: dict = field(default_factory=dict)


class KnowledgeGraph:
    def __init__(self) -> None:
        self.nodes: dict[str, Node] = {}
        self._alias: dict[str, str] = {}        # any identifier -> canonical key
        self.edges: list[Edge] = []
        self.rejected: list[str] = []           # edges refused, with the reason

    # ---------------------------------------------------------------- nodes --
    def add(self, kind: str, key: str, label: str = "", **identifiers) -> str:
        """Add or merge a node. Any shared identifier merges, never duplicates."""
        ids = {k: v for k, v in identifiers.items() if v}
        ids.setdefault(kind, key)
        existing = next((self._alias[v] for v in ids.values()
                         if v in self._alias), None)
        if existing is None and key in self._alias:
            existing = self._alias[key]
        if existing:
            node = self.nodes[existing]
            node.merge(Node(kind, key, label, ids))
            for v in ids.values():
                self._alias[v] = existing
            return existing
        node = Node(kind=kind, key=key, label=label or key, identifiers=ids)
        self.nodes[key] = node
        for v in ids.values():
            self._alias[v] = key
        self._alias[key] = key
        return key

    def resolve(self, identifier: str) -> Node | None:
        key = self._alias.get(identifier)
        return self.nodes.get(key) if key else None

    # ---------------------------------------------------------------- edges --
    def connect(self, source: str, target: str, relation: str,
                evidence: Evidence, **attrs) -> bool:
        """Create an edge. Refused, with a reason, if provenance is missing."""
        if evidence is None or evidence.grade is Grade.UNKNOWN:
            self.rejected.append(
                f"{source} -{relation}-> {target}: no grade on the evidence")
            return False
        if not evidence.usable:
            self.rejected.append(
                f"{source} -{relation}-> {target}: evidence status "
                f"{evidence.status.value}")
            return False
        s, t = self._alias.get(source), self._alias.get(target)
        if not s or not t:
            self.rejected.append(
                f"{source} -{relation}-> {target}: endpoint not in the graph")
            return False
        self.edges.append(Edge(
            source=s, target=t, relation=relation, grade=evidence.grade.value,
            agent=evidence.agent,
            sources=[{"db": x.db, "id": x.identifier, "url": x.url}
                     for x in evidence.sources],
            retrieved_at=evidence.retrieved_at, attrs=attrs))
        return True

    # --------------------------------------------------------------- queries --
    def neighbours(self, identifier: str, relation: str | None = None) -> list[dict]:
        key = self._alias.get(identifier)
        if not key:
            return []
        out = []
        for e in self.edges:
            if relation and e.relation != relation:
                continue
            if e.source == key:
                out.append({"node": self.nodes[e.target], "edge": e, "direction": "out"})
            elif e.target == key:
                out.append({"node": self.nodes[e.source], "edge": e, "direction": "in"})
        return out

    def provenance(self, identifier: str) -> list[dict]:
        """Every claim about this entity, with its grade and sources."""
        return [{"relation": n["edge"].relation, "grade": n["edge"].grade,
                 "agent": n["edge"].agent, "other": n["node"].label,
                 "sources": n["edge"].sources}
                for n in self.neighbours(identifier)]

    def summary(self) -> dict:
        kinds, grades, relations = {}, {}, {}
        for n in self.nodes.values():
            kinds[n.kind] = kinds.get(n.kind, 0) + 1
        for e in self.edges:
            grades[e.grade] = grades.get(e.grade, 0) + 1
            relations[e.relation] = relations.get(e.relation, 0) + 1
        return {"nodes": len(self.nodes), "edges": len(self.edges),
                "by_kind": kinds, "by_grade": grades, "by_relation": relations,
                "rejected_edges": len(self.rejected)}

    def to_json(self) -> str:
        return json.dumps({
            "nodes": [{"kind": n.kind, "key": k, "label": n.label,
                       "identifiers": n.identifiers} for k, n in self.nodes.items()],
            "edges": [{"source": e.source, "target": e.target,
                       "relation": e.relation, "grade": e.grade, "agent": e.agent,
                       "sources": e.sources} for e in self.edges],
        }, indent=1)


def build(run) -> KnowledgeGraph:
    """Assemble a graph from a finished orchestrator run."""
    g = KnowledgeGraph()
    if run.concept is None:
        return g
    disease = g.add("disease", run.concept.disease_id, run.concept.name)

    by_agent = {r.agent: r for r in run.records}
    disease_rec = by_agent.get("disease-intelligence")

    for t in run.targets:
        uni = t.uniprot or None
        node = g.add("target", t.symbol, t.symbol,
                     ensembl=t.ensembl_id, uniprot=uni)
        if disease_rec:
            g.connect(node, disease, "associated_with", disease_rec,
                      blind_score=t.blind_score, published_score=t.published_score,
                      drug_evidence=t.drug_channel)

        for key, relation in (("gene", "characterised_by"),
                              ("papers", "discussed_in"),
                              ("crispr", "perturbed_in"),
                              ("chemistry", "has_chemistry")):
            rec = getattr(t, key if key != "papers" else "papers", None)
            if not rec or not rec.get("grade"):
                continue
            ev = _rehydrate(rec)
            if key == "chemistry":
                for d in (rec.get("value") or {}).get("drugs", [])[:6]:
                    c = g.add("compound", d["name"], d["name"],
                              chembl=d.get("chembl_id"))
                    g.connect(c, node, "targets", ev, stage=d.get("stage"))
            elif key == "papers":
                for p in (rec.get("value") or {}).get("papers", [])[:5]:
                    pid = p.get("doi") or p.get("pmid")
                    if not pid:
                        continue
                    paper = g.add("paper", pid, p["title"][:70], doi=p.get("doi"),
                                  pmid=p.get("pmid"))
                    g.connect(paper, node, "discusses", ev, year=p.get("year"))
            else:
                g.connect(node, disease, relation, ev)
    return g


def _rehydrate(d: dict) -> Evidence:
    """Rebuild an Evidence from its serialised form, keeping grade and sources."""
    from .evidence import Source, Status
    ev = Evidence(agent=d.get("agent", "?"), question=d.get("question", ""))
    try:
        ev.grade = Grade(d.get("grade", "unknown"))
        ev.status = Status(d.get("status", "ok"))
    except ValueError:
        pass
    ev.sources = [Source(**{k: s.get(k, "") for k in
                           ("db", "identifier", "url", "title", "version")})
                  for s in d.get("sources", [])]
    ev.retrieved_at = d.get("retrieved_at", time.time())
    return ev
