"""LITERATURE RESEARCH AGENT — citable records, not a hit count.

The previous literature stage returned a number from PubMed. A number cannot be
cited, cannot be checked, and cannot be contradicted. This returns the records:
title, authors, year, journal, DOI, PMID, and the abstract where it is open.

Two rules it will not break:

  1. Nothing is invented. Every title, DOI and year comes from the API response.
     A fabricated citation in a scientific tool is the worst possible output,
     because it is the one a reader is least likely to check.

  2. A hit count is reported as attention, never as support. Ten thousand papers
     mentioning a gene and a disease together is a measure of how fashionable
     the pair is. The agent says so rather than letting the number imply weight.
"""
from __future__ import annotations

import time

from . import sources
from .evidence import Evidence, Grade, Source, Status, new

AGENT = "literature-research"

# Study designs, strongest first. Matched against title + abstract, which is a
# weak signal and labelled as such wherever it is shown.
DESIGN_HINTS = [
    ("randomised controlled trial", ("randomized controlled", "randomised controlled",
                                     "double-blind", "placebo-controlled")),
    ("meta-analysis / review", ("meta-analysis", "systematic review")),
    ("clinical study", ("phase 1", "phase 2", "phase 3", "phase i", "phase ii",
                        "phase iii", "in patients")),
    ("animal study", ("mouse", "mice", "murine", "rat model", "in vivo")),
    ("cell / in vitro", ("in vitro", "cell line", "knockdown", "knockout",
                         "transfect")),
]

CONTRADICTION_HINTS = ("no significant", "failed to", "did not improve", "no effect",
                       "contrary to", "could not be replicated", "no association",
                       "unsuccessful", "negative trial", "no difference")


def _design_of(text: str) -> str:
    low = text.lower()
    for label, keys in DESIGN_HINTS:
        if any(k in low for k in keys):
            return label
    return "unclassified"


def _paper(rec: dict) -> dict:
    doi = rec.get("doi") or ""
    pmid = rec.get("pmid") or ""
    abstract = rec.get("abstractText") or ""
    return {
        "title": rec.get("title", "").strip().rstrip("."),
        "authors": rec.get("authorString", ""),
        "journal": (rec.get("journalInfo") or {}).get("journal", {}).get("title", ""),
        "year": int(rec["pubYear"]) if str(rec.get("pubYear", "")).isdigit() else None,
        "doi": doi, "pmid": pmid, "pmcid": rec.get("pmcid") or "",
        "open_access": rec.get("isOpenAccess") == "Y",
        "citations": rec.get("citedByCount"),
        "design": _design_of(f"{rec.get('title','')} {abstract}"),
        "abstract": abstract[:600],
        "url": (f"https://doi.org/{doi}" if doi else
                f"https://europepmc.org/article/MED/{pmid}" if pmid else ""),
    }


# Sentences worth lifting from a full text: a claim about the pair, not method.
CLAIM_CUES = ("we show", "we found", "we demonstrate", "these results",
              "we conclude", "our findings", "taken together", "in conclusion",
              "this study shows", "suggest that")


def key_sentences(text: str, symbol: str, limit: int = 3) -> list[str]:
    """Author-stated conclusions that mention the target, verbatim.

    Verbatim is the point: a paraphrase of a scientific claim is a new claim
    that nobody wrote. These are quoted or they are not used.
    """
    out: list[str] = []
    for raw in text.replace("; ", ". ").split(". "):
        s = raw.strip()
        if len(s) < 40 or len(s) > 400:
            continue
        low = s.lower()
        if symbol.lower() in low and any(c in low for c in CLAIM_CUES):
            out.append(s if s.endswith(".") else s + ".")
            if len(out) >= limit:
                break
    return out


def review(symbol: str, disease: str, limit: int = 12, refresh: bool = False,
           read_full_text: int = 2) -> Evidence:
    """What the literature actually says about this target and this disease."""
    t0 = time.time()
    query = f'"{symbol}" AND "{disease}"'
    ev = new(AGENT, f"what is published on {symbol} in {disease}?")

    try:
        res = sources.europepmc(query, page_size=limit, refresh=refresh)
    except sources.SourceError as exc:
        return ev.fail(f"Europe PMC search failed: {exc}")

    hits = int(res.get("hitCount", 0))
    records = (res.get("resultList") or {}).get("result") or []
    if not records:
        ev.empty(f"no indexed publication mentions {symbol} together with {disease}")
        ev.value = {"hit_count": 0, "papers": []}
        ev.seconds = round(time.time() - t0, 2)
        return ev

    papers = [_paper(r) for r in records]
    papers.sort(key=lambda p: (p["citations"] or 0), reverse=True)

    for p in papers[:6]:
        ev.sources.append(Source(
            db="Europe PMC", identifier=p["doi"] or p["pmid"] or p["title"][:40],
            url=p["url"], title=p["title"], year=p["year"]))

    # possible contradictions, flagged for a human rather than resolved
    for p in papers:
        low = (p["title"] + " " + p["abstract"]).lower()
        if any(h in low for h in CONTRADICTION_HINTS):
            ev.contradictions.append(
                f"{p['title'][:90]} ({p['year']}) — contains negative-result language; "
                f"read it before relying on the positive ones")

    # Read the full text of the most-cited open-access records, where the
    # publisher has made that legal and Europe PMC hosts it.
    read = 0
    for p in papers:
        if read >= read_full_text or not p.get("open_access") or not p.get("pmcid"):
            continue
        try:
            text = sources.europepmc_fulltext(p["pmcid"], refresh=refresh)
        except sources.SourceError:
            continue                       # one article failing is not the agent failing
        if text:
            p["key_sentences"] = key_sentences(text, symbol)
            p["full_text_read"] = True
            read += 1

    years = [p["year"] for p in papers if p["year"]]
    designs = {}
    for p in papers:
        designs[p["design"]] = designs.get(p["design"], 0) + 1
    strongest = next((lbl for lbl, _ in DESIGN_HINTS if lbl in designs), "unclassified")

    ev.value = {"hit_count": hits, "returned": len(papers), "papers": papers,
                "designs": designs, "strongest_design": strongest,
                "newest": max(years) if years else None,
                "oldest": min(years) if years else None}
    ev.grade = Grade.PUBLISHED
    ev.summary = (f"{hits} indexed publications mention {symbol} with {disease}; "
                  f"the {len(papers)} most cited span {min(years) if years else '?'}–"
                  f"{max(years) if years else '?'}, strongest design seen: {strongest}.")
    ev.uncertainty = (
        "A hit count measures attention, not support: a well-studied pair accumulates "
        "papers whether or not the association holds. Study design is inferred from "
        "title and abstract text and is indicative only.")
    ev.limitations.append("Only the top records by citation are inspected, so this is "
                          "not a systematic review.")
    if not any(p["open_access"] for p in papers):
        ev.limitations.append("None of the returned records is open access, so only "
                              "titles and metadata were read.")
    ev.status = Status.OK
    ev.seconds = round(time.time() - t0, 2)
    return ev
