"""CRISPR KNOWLEDGE AGENT — what the literature says about perturbing a gene.

SCOPE, AND WHY IT IS DRAWN HERE

This agent is research-oriented by design. It summarises published gene-editing
work, explains approaches at an overview level, and connects perturbation
findings to target hypotheses. It does **not** design guide RNAs, choose
delivery vehicles, specify concentrations, or emit anything that reads as a
laboratory procedure.

That boundary is not squeamishness. A guide sequence or a protocol produced by a
tool that cannot check it is a specific, actionable instruction with no
validation behind it — and off-target editing is the failure mode of the whole
field. Published literature about editing is evidence; a generated protocol is a
liability wearing the costume of evidence. Anyone who needs the second thing
needs a specialist tool and a wet lab, and this agent says so.

It is also independent. CRISPR-GPT's repository carries no licence (LICENSES.md),
so nothing here derives from it.
"""
from __future__ import annotations

import time

from . import sources
from .evidence import Evidence, Grade, Source, Status, new

AGENT = "crispr-knowledge"

# Editing modalities, with what each actually does and what it cannot tell you.
MODALITIES = {
    "knockout": {
        "what": "Cas9 cuts the gene; error-prone repair disrupts the reading frame.",
        "tells_you": "whether losing the protein entirely changes the phenotype",
        "caveat": "complete loss is not what a drug does — an inhibitor usually "
                  "reduces activity partially, and genetic compensation can mask effects",
    },
    "knockdown": {
        "what": "CRISPRi represses transcription without cutting DNA.",
        "tells_you": "the effect of reduced expression, closer to partial inhibition",
        "caveat": "reduces protein level, not protein function; a scaffolding role "
                  "survives inhibition but not knockdown",
    },
    "activation": {
        "what": "CRISPRa increases transcription of the target gene.",
        "tells_you": "whether more of the protein drives the phenotype",
        "caveat": "overexpression phenotypes are frequently artefacts of dosage",
    },
    "base_editing": {
        "what": "Chemically converts one base to another without a double-strand break.",
        "tells_you": "the consequence of a specific point variant",
        "caveat": "limited to certain substitutions and a narrow editing window",
    },
    "prime_editing": {
        "what": "Writes a templated edit at a target site.",
        "tells_you": "the consequence of a defined sequence change",
        "caveat": "lower efficiency; strongly sequence-context dependent",
    },
}

SEARCH_TERMS = ('("CRISPR" OR "CRISPRi" OR "CRISPRa" OR "knockout" OR '
                '"base editing" OR "prime editing")')

# Evidence that a perturbation study found nothing — the kind of result that is
# published quietly and read rarely.
NEGATIVE_HINTS = ("no phenotype", "dispensable", "not required", "no significant "
                  "effect", "viable", "compensat", "redundan")


def perturbation_evidence(symbol: str, disease: str | None = None,
                          limit: int = 10, refresh: bool = False) -> Evidence:
    """Published gene-perturbation work on this target."""
    t0 = time.time()
    q = f'"{symbol}" AND {SEARCH_TERMS}'
    if disease:
        q += f' AND "{disease}"'
    ev = new(AGENT, f"what happens when {symbol} is perturbed?")

    try:
        res = sources.europepmc(q, page_size=limit, refresh=refresh)
    except sources.SourceError as exc:
        return ev.fail(f"Europe PMC search failed: {exc}")

    records = (res.get("resultList") or {}).get("result") or []
    if not records:
        ev.empty(f"no indexed publication describes CRISPR or knockout work on {symbol}"
                 + (f" in {disease}" if disease else ""))
        ev.value = {"hit_count": 0, "studies": [], "modalities": MODALITIES}
        ev.limitations.append(
            "Absence of published perturbation work is a gap in the literature, not "
            "evidence that perturbing this gene does nothing.")
        ev.seconds = round(time.time() - t0, 2)
        return ev

    studies, seen_modalities = [], set()
    for r in records:
        blob = f"{r.get('title','')} {r.get('abstractText','')}".lower()
        mods = _modalities_in(blob)
        seen_modalities.update(mods)
        doi, pmid = r.get("doi") or "", r.get("pmid") or ""
        studies.append({
            "title": (r.get("title") or "").strip().rstrip("."),
            "year": int(r["pubYear"]) if str(r.get("pubYear", "")).isdigit() else None,
            "modalities": mods or ["unclear from title/abstract"],
            "negative_signal": any(h in blob for h in NEGATIVE_HINTS),
            "doi": doi, "pmid": pmid, "citations": r.get("citedByCount"),
            "url": (f"https://doi.org/{doi}" if doi
                    else f"https://europepmc.org/article/MED/{pmid}" if pmid else ""),
        })

    studies.sort(key=lambda s: (s["citations"] or 0), reverse=True)
    for s in studies[:6]:
        ev.sources.append(Source(db="Europe PMC",
                                 identifier=s["doi"] or s["pmid"] or s["title"][:40],
                                 url=s["url"], title=s["title"], year=s["year"]))

    for s in studies:
        if s["negative_signal"]:
            ev.contradictions.append(
                f"{s['title'][:90]} ({s['year']}) — language suggests the perturbation "
                f"produced little or no phenotype, or was compensated")

    ev.value = {
        "hit_count": int(res.get("hitCount", 0)),
        "studies": studies,
        "modalities_seen": sorted(seen_modalities),
        "modalities": {m: MODALITIES[m] for m in sorted(seen_modalities)} or MODALITIES,
    }
    ev.grade = Grade.PUBLISHED
    ev.summary = (
        f"{ev.value['hit_count']} publications describe perturbation work involving "
        f"{symbol}" + (f" in {disease}" if disease else "") + ". "
        f"Approaches seen: {', '.join(sorted(seen_modalities)) or 'not clear from abstracts'}.")
    ev.uncertainty = (
        "Modality is inferred from title and abstract text, not from the methods "
        "section. A knockout phenotype is evidence about losing the protein entirely, "
        "which is not what an inhibitor does.")
    ev.limitations += [
        "Research overview only. This agent does not design guide RNAs, choose "
        "delivery methods, or produce experimental protocols.",
        "Published perturbation work is biased toward positive results; genes that "
        "were edited with no phenotype are under-reported.",
    ]
    ev.status = Status.OK
    ev.seconds = round(time.time() - t0, 2)
    return ev


# Each modality needs a CRISPR-SPECIFIC cue, not a bare biological word.
#
# The first version matched "activation" anywhere, so every review of "NF-kB
# pathway activation" was classified as a CRISPRa experiment. Biological
# activation and transcriptional activation by dCas9 are unrelated, and the
# agent was reporting the wrong experiment type on real papers. Same shape as
# the pseudokinase bug in the gene agent: a substring match producing a
# specific, confident, wrong claim.
MODALITY_CUES = {
    "knockdown":     ("crispri", "crispr interference", "crispr knockdown",
                      "dcas9-krab", "crispr-mediated knockdown"),
    "activation":    ("crispra", "crispr activation", "crispr-mediated activation",
                      "dcas9-vp64", "sam system", "synergistic activation mediator"),
    "base_editing":  ("base editing", "base editor", "cytosine base editor",
                      "adenine base editor"),
    "prime_editing": ("prime editing", "prime editor", "pegrna"),
    "knockout":      ("crispr knockout", "crispr/cas9", "crispr-cas9", "cas9",
                      "sgrna", "single guide rna", "crispr screen",
                      "knockout mice", "knockout mouse", "ko mice"),
}


def _modalities_in(text: str) -> list[str]:
    return [m for m, cues in MODALITY_CUES.items() if any(c in text for c in cues)]


def explain_modality(name: str) -> dict | None:
    """Overview-level explanation of one approach. No operational parameters."""
    return MODALITIES.get(name)
