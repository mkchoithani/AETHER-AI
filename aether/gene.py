"""GENE INTELLIGENCE AGENT — what is this gene, and what is known about the protein.

Sits between the disease agent, which says a gene is *associated* with a disease,
and the chemistry examiner, which says whether the protein can be modelled. This
agent answers the question in between: what is it, where is it, what does it do,
and is any of that curated rather than inferred.

Everything here is a lookup against a curated resource. Nothing is generated. A
gene's function is either in UniProt's curated record or we say we do not have
it, because a plausible sentence about a protein's function is exactly the kind
of output that gets believed and should not be.
"""
from __future__ import annotations

import time

from . import sources
from .evidence import Evidence, Grade, Source, Status, new

AGENT = "gene-intelligence"


def _function_text(entry: dict) -> tuple[str, bool]:
    """UniProt's curated FUNCTION comment, and whether it is experimental.

    Returns ("", False) rather than a guess when the entry has no function
    comment, which is common for poorly studied proteins and is itself a finding.
    """
    for c in entry.get("comments", []):
        if c.get("commentType") == "FUNCTION":
            texts = c.get("texts") or []
            if texts:
                val = texts[0].get("value", "")
                ev = texts[0].get("evidences") or []
                # ECO:0000269 is "experimental evidence used in manual assertion"
                experimental = any("0000269" in (e.get("evidenceCode") or "") for e in ev)
                return val, experimental
    return "", False


def _domains(entry: dict) -> list[str]:
    out = []
    for f in entry.get("features", []):
        if f.get("type") == "Domain":
            d = f.get("description") or ""
            if d:
                out.append(d)
    return out[:8]


def _locations(entry: dict) -> list[str]:
    """Distinct subcellular locations, in the order UniProt lists them.

    UniProt repeats a location once per isoform or per supporting note, so the
    raw list reads "Cytoplasm, Cytoskeleton, Cytoplasm". Deduplicated here
    rather than in the interface, so every consumer gets the same answer.
    """
    out: list[str] = []
    for c in entry.get("comments", []):
        if c.get("commentType") == "SUBCELLULAR LOCATION":
            for loc in c.get("subcellularLocations", []):
                v = (loc.get("location") or {}).get("value")
                if v and v not in out:
                    out.append(v)
    return out[:6]


def _disease_links(entry: dict) -> list[str]:
    out = []
    for c in entry.get("comments", []):
        if c.get("commentType") == "DISEASE":
            d = c.get("disease") or {}
            if d.get("diseaseId"):
                out.append(d["diseaseId"])
    return out[:8]


def profile(symbol: str, uniprot: str | None = None, refresh: bool = False) -> Evidence:
    """Everything curated about one gene and its protein, as one evidence record."""
    t0 = time.time()
    ev = new(AGENT, f"what is known about {symbol}?")

    try:
        gene = sources.ensembl_gene(symbol, refresh=refresh)
    except sources.SourceError as exc:
        return ev.fail(f"Ensembl lookup failed for {symbol}: {exc}")

    if gene is None:
        ev.empty(f"{symbol} is not a recognised human gene symbol in Ensembl")
        ev.seconds = round(time.time() - t0, 2)
        return ev

    value: dict = {
        "symbol": symbol,
        "ensembl_id": gene.get("id"),
        "biotype": gene.get("biotype"),
        "chromosome": gene.get("seq_region_name"),
        "start": gene.get("start"), "end": gene.get("end"),
        "strand": gene.get("strand"),
        "description": (gene.get("description") or "").split(" [Source")[0],
        "assembly": gene.get("assembly_name"),
    }
    ev.sources.append(Source(
        db="Ensembl", identifier=gene.get("id", symbol),
        url=f"https://www.ensembl.org/Homo_sapiens/Gene/Summary?g={gene.get('id')}",
        title=f"{symbol} gene record", version=gene.get("assembly_name", "")))

    # ---- protein side, when we have an accession to look up -----------------
    if uniprot:
        try:
            entry = sources.uniprot_entry(uniprot, refresh=refresh)
        except sources.SourceError as exc:
            # The gene half succeeded; report the protein half as missing rather
            # than discarding both or pretending the protein has no function.
            ev.limitations.append(f"UniProt lookup failed ({exc}); protein-level "
                                  f"function, domains and localisation are unknown here")
            entry = None
        if entry:
            fn, experimental = _function_text(entry)
            value.update({
                "uniprot": entry.get("primaryAccession"),
                "protein_name": ((entry.get("proteinDescription") or {})
                                 .get("recommendedName", {})
                                 .get("fullName", {}).get("value")),
                "function": fn or None,
                "function_experimental": experimental,
                "domains": _domains(entry),
                "localisation": _locations(entry),
                "uniprot_diseases": _disease_links(entry),
                "length": (entry.get("sequence") or {}).get("length"),
            })
            ev.sources.append(Source(
                db="UniProt", identifier=entry.get("primaryAccession", uniprot),
                url=f"https://www.uniprot.org/uniprotkb/{entry.get('primaryAccession')}",
                title=value.get("protein_name") or symbol))
            if not fn:
                ev.limitations.append(
                    "UniProt carries no curated FUNCTION statement for this protein. "
                    "That is a real gap in the literature, not a lookup failure, and "
                    "no function is inferred here to fill it.")
    else:
        ev.limitations.append("no UniProt accession supplied, so this record is "
                              "gene-level only")

    # ---- grade the record by what actually backed it ------------------------
    if value.get("function_experimental"):
        ev.grade = Grade.PUBLISHED          # curated from experimental papers
        ev.uncertainty = ("Function is curated from experimental literature. It "
                          "describes the protein, not its role in any one disease.")
    elif value.get("function"):
        ev.grade = Grade.AGGREGATED         # curated, but by similarity/inference
        ev.uncertainty = ("Function is curated but not flagged as experimentally "
                          "determined; parts may be inferred from homology.")
    else:
        ev.grade = Grade.AGGREGATED
        ev.uncertainty = "Locus and biotype only; no curated protein function available."

    ev.value = value
    ev.summary = _describe(value)
    ev.status = Status.OK
    ev.seconds = round(time.time() - t0, 2)
    return ev


def _describe(v: dict) -> str:
    bits = [f"{v['symbol']} ({v.get('ensembl_id')}) is a {v.get('biotype','?')} gene "
            f"on chromosome {v.get('chromosome','?')}"]
    if v.get("protein_name"):
        bits.append(f"encoding {v['protein_name']}")
    if v.get("length"):
        bits.append(f"{v['length']} aa")
    if v.get("domains"):
        bits.append("domains: " + ", ".join(v["domains"][:3]))
    if v.get("localisation"):
        bits.append("found in " + ", ".join(v["localisation"][:2]))
    return "; ".join(bits) + "."


# Domain names that contain the word "kinase" while describing something that
# does not catalyse phosphorylation. A substring match on "kinase" reported
# CARD14 -- a MAGUK scaffold whose guanylate-kinase-like domain is catalytically
# dead -- as a precedented kinase target. That is a wrong claim about
# druggability attached to a real gene, which is worse than saying nothing, so
# the exclusions are explicit and listed.
PSEUDOKINASE_DOMAINS = ("guanylate kinase", "kinase-like", "pseudokinase",
                        "kinase homology", "inactive kinase")


def _has_real_kinase_domain(domains: list[str], name: str) -> bool:
    for d in domains:
        dl = d.lower()
        if "kinase" not in dl:
            continue
        if any(x in dl for x in PSEUDOKINASE_DOMAINS):
            continue
        return True
    nl = name.lower()
    return "kinase" in nl and not any(x in nl for x in PSEUDOKINASE_DOMAINS)


def tractability_note(v: dict) -> str:
    """A cautious read on whether this looks like a druggable protein class.

    Deliberately a sentence about protein class, not a score. A real tractability
    assessment needs the chemistry examiner, which measures rather than guesses.
    """
    domains = v.get("domains") or []
    doms = " ".join(domains).lower()
    name = (v.get("protein_name") or "")
    loc = " ".join(v.get("localisation") or []).lower()
    if _has_real_kinase_domain(domains, name):
        return ("Catalytic kinase domain present — a protein class with extensive "
                "precedent for small-molecule inhibition, which says nothing about "
                "this target in particular.")
    if "kinase" in doms:
        return ("Carries a kinase-LIKE domain with no catalytic activity (for example "
                "a MAGUK guanylate-kinase fold). Not a kinase target; the name is a "
                "fold description.")
    if "membrane" in loc and ("receptor" in name or "gpcr" in name):
        return "Membrane receptor — precedented class, but structure work is harder."
    if "transcription" in name or "zinc finger" in doms:
        return ("Transcription-factor-like — historically difficult to drug with small "
                "molecules.")
    return "No obvious class precedent either way from the curated annotation."
