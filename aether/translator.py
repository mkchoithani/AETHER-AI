"""BIOLOGY TRANSLATOR — plain English in, a resolvable disease concept out.

This is the stage that decides what the rest of the platform is working on, so
it is the stage most able to waste everything downstream. It makes exactly one
claim: that the phrase a user typed corresponds to a concept the evidence layer
can look up. It does not interpret intent, diagnose, or pick between diseases.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

from . import sources

# Phrases people type that are processes, syndromes or body systems rather than
# a single disease. Matching one is not an error; silently resolving it is.
TOO_BROAD = {
    "fibrosis", "cancer", "tumour", "tumor", "inflammation", "pain", "ageing",
    "aging", "dementia", "arthritis", "infection", "autoimmune disease",
    "neurodegeneration", "obesity", "diabetes", "stroke", "allergy",
}

# Phrasings a researcher actually types. Each captures the disease as the tail
# after a preposition. Ordered longest-intent first so "a treatment for X" is not
# truncated by the bare "for X" rule.
PATTERNS = [
    re.compile(r"\b(?:find|discover|design|make|develop|identify|suggest|propose)\b"
               r".*?\b(?:treatment|drug|therapy|target|medicine|cure|inhibitor)s?\b"
               r".*?\b(?:for|against|in)\b\s+(?P<d>.+)", re.I),
    re.compile(r"\bwhat\b.*?\b(?:target|targets|treat|treatment|drug)s?\b"
               r".*?\b(?:for|in|against)\b\s+(?P<d>.+)", re.I),
    re.compile(r"\b(?:treatment|drug|therapy|target|medicine|cure|inhibitor)s?\s+"
               r"(?:for|against|in)\s+(?P<d>.+)", re.I),
    re.compile(r"^(?:about|on|regarding)\s+(?P<d>.+)", re.I),
    # General fallback: a question built around any preposition, e.g.
    # "what is in clinical trials for psoriasis", "CRISPR work on CARD14",
    # "structure of TYK2". Listed last so the specific framings win first.
    re.compile(r"\b(?:for|in|against|about|on|of|with)\s+(?P<d>[a-z0-9][^?.!,]{2,})$", re.I),
]

# Words that are never a disease, stripped from the front of a captured phrase
# so "clinical trials for psoriasis" does not resolve as "clinical trials".
NOT_A_DISEASE = re.compile(
    r"^(?:clinical\s+trials?|trials?|studies|research|papers?|literature|"
    r"treatments?|drugs?|therapies|targets?|structures?|genes?|proteins?|"
    r"crispr(?:\s+\w+)?|work|evidence|data)\s+(?:for|in|on|against|of)\s+",
    re.I)
LEADING_ARTICLE = re.compile(r"^(?:a|an|the|new|novel|better)\s+", re.I)


@dataclass
class DiseaseConcept:
    query: str
    disease_id: str
    name: str
    candidates: list[dict] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def confident(self) -> bool:
        return not self.warnings


def extract_disease_phrase(text: str) -> str:
    """Pull the disease out of a conversational request.

    "Find a new treatment for idiopathic pulmonary fibrosis" -> the last clause.
    Deliberately a small regex and not a language model: a model here would
    paraphrase, and a paraphrased disease name resolves to a different concept
    without anybody noticing.
    """
    text = text.strip().rstrip("?.!").strip()
    for pat in PATTERNS:
        m = pat.search(text)
        if m:
            tail = m.group("d").strip().rstrip("?.!").strip()
            while True:
                stripped = LEADING_ARTICLE.sub("", tail)
                if stripped == tail:
                    break
                tail = stripped
            tail = NOT_A_DISEASE.sub("", tail).strip()
            if tail:
                return tail
    # No recognised framing: treat the whole thing as the disease name. A bare
    # "psoriasis" is the commonest query of all and must not need a sentence
    # around it.
    return LEADING_ARTICLE.sub("", text)


def translate(text: str, refresh: bool = False) -> DiseaseConcept:
    """Resolve to a disease id the evidence layer indexes.

    Resolved through the evidence provider's own search rather than a general
    ontology service. An earlier version used EMBL-EBI's OLS, which returns
    valid, correct ontology terms that the evidence layer does not index: the
    next stage then received a real identifier with nothing behind it and
    reported "no known targets" for diseases with dozens of approved drugs.
    A valid identifier is not the same thing as a resolvable one.
    """
    phrase = extract_disease_phrase(text)
    q = (f'{{ search(queryString:"{_escape(phrase)}", entityNames:["disease"], '
         f'page:{{index:0,size:8}}){{ hits{{ id name }} }} }}')
    hits = sources.graphql(q, refresh=refresh).get("search", {}).get("hits", [])
    if not hits:
        raise sources.SourceError(
            f"no disease concept matches {phrase!r}. Try a specific disease name "
            f"rather than a symptom or a body system.")

    top = hits[0]
    concept = DiseaseConcept(
        query=text, disease_id=top["id"], name=top.get("name", top["id"]),
        candidates=[{"id": h["id"], "name": h.get("name", "")} for h in hits[:6]])

    if phrase.strip().lower() in TOO_BROAD:
        concept.warnings.append(
            f"{phrase!r} names a process or a family, not one disease. Resolved to "
            f"{concept.name!r}, which is a choice a biologist should make, not a "
            f"string match.")

    # A top hit whose name is far from what was asked is a silent substitution.
    if not _overlaps(phrase, concept.name):
        concept.warnings.append(
            f"the closest indexed concept is {concept.name!r}, which does not share "
            f"wording with {phrase!r}. Check it is the disease you meant.")

    if len(hits) > 1:
        others = ", ".join(f"{h['name']} ({h['id']})" for h in hits[1:4])
        concept.warnings.append(f"other close matches were: {others}")
    return concept


def _overlaps(a: str, b: str) -> bool:
    stop = {"the", "of", "and", "a", "disease", "disorder", "syndrome"}
    wa = {w for w in re.findall(r"[a-z]+", a.lower()) if w not in stop and len(w) > 3}
    wb = {w for w in re.findall(r"[a-z]+", b.lower()) if w not in stop and len(w) > 3}
    return bool(wa & wb) if wa else True


def _escape(s: str) -> str:
    return s.replace("\\", "").replace('"', " ")
