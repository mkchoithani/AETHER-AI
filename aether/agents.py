"""The three parallel agents, and what each one is worth.

  DISEASE AGENT      what the evidence base links to this disease
  LITERATURE AGENT   what has been written, and how recently
  RESEARCH AGENT     what is being tried in humans right now

They are separate because they fail separately and they lie differently. The
disease agent inherits whatever bias is in the evidence aggregation. The
literature agent measures attention, not truth. The research agent measures what
somebody could afford to run. None of the three is combined into a single score,
because a single score would hide exactly those differences.
"""
from __future__ import annotations

import urllib.parse
from dataclasses import dataclass, field

from . import sources

# Evidence channels that exist only because a drug already exists. Ranking with
# these and then judging the ranking against known drugs grades the platform on
# its own answer sheet.
DRUG_DERIVED = {"known_drug", "clinical"}

ALL_DATATYPES = ("genetic_association", "genetic_literature", "somatic_mutation",
                 "known_drug", "clinical", "affected_pathway", "rna_expression",
                 "animal_model", "literature")


@dataclass
class Target:
    symbol: str
    ensembl_id: str
    published_score: float        # the evidence provider's own, as returned
    blind_score: float            # ours, drug-derived channels removed
    channels: dict[str, float]
    uniprot: str | None = None
    literature: dict = field(default_factory=dict)
    research: dict = field(default_factory=dict)
    structure: dict = field(default_factory=dict)
    tractability: object | None = None
    gene: dict = field(default_factory=dict)      # gene-intelligence evidence record
    papers: dict = field(default_factory=dict)    # literature evidence record
    crispr: dict = field(default_factory=dict)    # perturbation evidence record
    chemistry: dict = field(default_factory=dict) # chemistry-landscape record

    @property
    def drug_channel(self) -> float:
        vals = [v for k, v in self.channels.items() if k in DRUG_DERIVED]
        return round(max(vals), 4) if vals else 0.0

    @property
    def novel(self) -> bool:
        """No drug-derived evidence at all: nobody has taken it to the clinic."""
        return self.drug_channel == 0.0


def harmonic_sum(scores, slots: int = len(ALL_DATATYPES)) -> float:
    """AetherAI's evidence aggregation. NOT the provider's formula.

    This was first documented as "their formula over a subset of channels". That
    was false, and measuring it is how we know: across 36 targets carrying no
    drug-derived channel -- where the two must agree exactly if the formula
    matched -- it reproduced their published score ZERO times, running on average
    0.151 high and up to 0.239 high. They weight data *sources*; this weights
    data *types*. Rather than reverse-engineer a weighting we would then have to
    defend, this is declared as our own, and the two scores are never subtracted
    from one another. They are compared only as rival rankings, which is valid
    however each was computed.

    The denominator is fixed over every possible channel, so a target with two
    kinds of evidence cannot outrank one with six by having fewer terms.
    """
    vals = sorted(scores, reverse=True)
    if not vals:
        return 0.0
    num = sum(v / (i + 1) ** 2 for i, v in enumerate(vals))
    den = sum(1 / (i + 1) ** 2 for i in range(slots))
    return num / den


def disease_agent(disease_id: str, size: int = 60, refresh: bool = False) -> list[Target]:
    """Disease -> targets, scored twice: as published, and blind to existing drugs."""
    q = f'''{{ disease(efoId:"{disease_id}"){{ name
      associatedTargets(page:{{index:0,size:{size}}}){{ count rows{{
        score target{{ id approvedSymbol proteinIds{{ id source }} }}
        datatypeScores{{ id score }} }} }} }} }}'''
    data = sources.graphql(q, refresh=refresh)
    disease = data.get("disease")
    if not disease:
        raise sources.SourceError(f"the evidence layer has no disease {disease_id}")
    out: list[Target] = []
    for row in disease["associatedTargets"]["rows"]:
        channels = {d["id"]: d["score"] for d in row["datatypeScores"]}
        clean = {k: v for k, v in channels.items() if k not in DRUG_DERIVED}
        uni = next((p["id"] for p in (row["target"].get("proteinIds") or [])
                    if p.get("source") == "uniprot_swissprot"), None)
        out.append(Target(
            symbol=row["target"]["approvedSymbol"], ensembl_id=row["target"]["id"],
            published_score=round(row["score"], 4),
            blind_score=round(harmonic_sum(clean.values()), 4),
            channels={k: round(v, 4) for k, v in channels.items()}, uniprot=uni))
    out.sort(key=lambda t: t.blind_score, reverse=True)
    return out


def literature_agent(symbol: str, disease_name: str, refresh: bool = False) -> dict:
    """Published attention on this pair. A count, never folded into a score."""
    pair = f'"{symbol}"[All Fields] AND "{disease_name}"[All Fields]'
    try:
        total = sources.pubmed_count(pair, refresh=refresh)
        recent = sources.pubmed_count(
            f'{pair} AND ("2023"[PDAT] : "3000"[PDAT])', refresh=refresh) if total else 0
        ids = sources.pubmed_ids(pair, 5, refresh=refresh) if total else []
        return {"ok": True, "papers": total, "papers_since_2023": recent, "pmids": ids}
    except sources.SourceError as exc:
        # Reported as a failure, never as zero. "0 papers" is a finding; a failed
        # lookup is not, and the two must not render the same way.
        return {"ok": False, "error": str(exc), "papers": None}


def research_agent(symbol: str, disease_name: str, refresh: bool = False) -> dict:
    """What is in human trials right now for this target and disease.

    Distinct from the literature agent on purpose: a paper means somebody looked,
    a trial means somebody paid. It is also the clearest signal that a target is
    NOT novel, which matters when the blind score is trying to be.
    """
    try:
        studies = sources.clinical_trials(disease_name, symbol, refresh=refresh)
    except sources.SourceError as exc:
        return {"ok": False, "error": str(exc), "trials": None}
    phases, statuses = set(), set()
    for s in studies.get("studies", []):
        proto = s.get("protocolSection", {})
        for p in (proto.get("designModule", {}).get("phases") or []):
            phases.add(p)
        st = proto.get("statusModule", {}).get("overallStatus")
        if st:
            statuses.add(st)
    return {"ok": True, "trials": studies.get("count", 0),
            "phases": sorted(phases), "statuses": sorted(statuses),
            "recruiting": "RECRUITING" in statuses}
