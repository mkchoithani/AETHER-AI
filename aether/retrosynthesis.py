"""RETROSYNTHESIS INTELLIGENCE — feasibility and literature, not instructions.

The brief draws the line and it is the right one: provide literature-supported
synthesis information, high-level route feasibility and availability metadata
with citations — and **do not generate executable synthesis protocols or
operational chemical instructions.**

That is not timidity. A route proposed by a tool that cannot test it is a set of
instructions nobody has validated, for reactions that can be hazardous, handed
to whoever is most likely to trust it. What a researcher can act on safely is:
how hard does this look, is it purchasable already, and who has published a
synthesis. All three are answerable without telling anyone to mix anything.

So this agent reports a difficulty estimate, a bond-level view of where a
molecule would most likely come apart, purchasability, and papers. It emits no
reagents, no conditions, no stoichiometry, no order of operations.
"""
from __future__ import annotations

import os
import sys
import time

from . import literature, molecule, sources
from .evidence import Evidence, Grade, Source, Status, new

AGENT = "retrosynthesis-intelligence"

# Ertl & Schuffenhauer's synthetic accessibility score, 1 (easy) to 10 (hard).
# A heuristic over fragment frequency in known compounds plus complexity
# penalties — not a route, and not a prediction that any route exists.
SA_BANDS = (
    (3.0, "routine", "fragments common in known compounds; a competent medicinal "
                     "chemistry group would not consider this a problem"),
    (5.0, "moderate", "some uncommon fragments or stereocentres; a real but "
                      "ordinary synthetic effort"),
    (7.0, "demanding", "rare fragments, dense stereochemistry or strained motifs; "
                       "expect a dedicated route-development effort"),
    (10.1, "severe", "unusual by the standards of known compounds; treat any "
                     "timeline estimate with suspicion"),
)


def _sascorer():
    try:
        from rdkit.Chem import RDConfig
        path = os.path.join(RDConfig.RDContribDir, "SA_Score")
        if path not in sys.path:
            sys.path.append(path)
        import sascorer
        return sascorer
    except Exception:                                  # noqa: BLE001
        return None


def _band(score: float) -> tuple[str, str]:
    for limit, label, note in SA_BANDS:
        if score < limit:
            return label, note
    return SA_BANDS[-1][1], SA_BANDS[-1][2]


def feasibility(smiles: str | None = None, *, name: str | None = None,
                with_literature: bool = True, refresh: bool = False) -> Evidence:
    """How hard does this look, is it purchasable, and who has published on it."""
    t0 = time.time()
    ev = new(AGENT, f"how hard would {name or smiles} be to make?")

    kit = molecule._rdkit()
    if kit is None:
        return ev.fail("RDKit is not installed; no feasibility estimate is possible")

    base = molecule.describe(smiles, name=name, refresh=refresh)
    if not base.usable:
        ev.status, ev.summary = base.status, base.summary
        ev.seconds = round(time.time() - t0, 2)
        return ev

    computed = base.value.get("computed") or {}
    smi = computed.get("canonical_smiles") or smiles
    Chem = kit[0]
    mol = Chem.MolFromSmiles(smi)

    sa = _sascorer()
    if sa is None:
        ev.limitations.append("SA_Score contrib module unavailable; no difficulty "
                              "estimate could be computed")
        score = None
        label = note = None
    else:
        score = round(sa.calculateScore(mol), 2)
        label, note = _band(score)

    # Where the molecule would most plausibly be disconnected. Bond positions,
    # NOT a route: naming the bonds a retrosynthesis would consider is a
    # structural observation; naming reagents to break them is an instruction.
    from rdkit.Chem import BRICS
    brics = list(BRICS.FindBRICSBonds(mol))
    disconnections = len(brics)

    value = {
        "name": name, "smiles": smi,
        "sa_score": score, "difficulty": label, "difficulty_note": note,
        "plausible_disconnections": disconnections,
        "stereocentres": computed.get("stereocentres"),
        "rings": computed.get("rings"),
        "heavy_atoms": computed.get("heavy_atoms"),
    }

    # ---- is it simply purchasable? -----------------------------------------
    if name:
        try:
            rec = sources.pubchem_compound(name, refresh=refresh)
        except sources.SourceError:
            rec = None
        if rec:
            value["pubchem_cid"] = rec.get("CID")
            value["catalogued"] = True
            ev.sources.append(Source(
                db="PubChem", identifier=str(rec.get("CID")),
                url=f"https://pubchem.ncbi.nlm.nih.gov/compound/{rec.get('CID')}",
                title=f"{name} — catalogued compound record"))
        else:
            value["catalogued"] = False

    # ---- who has published a synthesis -------------------------------------
    if with_literature and name:
        lit = literature.review(name, "synthesis", limit=6, refresh=refresh,
                                read_full_text=0)
        if lit.usable:
            papers = (lit.value or {}).get("papers", [])
            value["synthesis_literature"] = [
                {"title": p["title"], "year": p["year"], "doi": p["doi"],
                 "url": p["url"]} for p in papers[:4]]
            for p in papers[:3]:
                ev.sources.append(Source(
                    db="Europe PMC", identifier=p["doi"] or p["pmid"],
                    url=p["url"], title=p["title"], year=p["year"]))
        elif lit.status is Status.FAILED:
            ev.limitations.append(f"synthesis literature lookup failed: {lit.summary}")

    ev.value = value
    ev.grade = Grade.PREDICTED if score is not None else Grade.UNKNOWN
    ev.status = Status.OK
    bits = []
    if score is not None:
        bits.append(f"SA score {score} ({label})")
    if value.get("catalogued"):
        bits.append("already catalogued as a known compound")
    bits.append(f"{disconnections} plausible disconnection"
                f"{'s' if disconnections != 1 else ''}")
    if computed.get("stereocentres"):
        bits.append(f"{computed['stereocentres']} stereocentre"
                    f"{'s' if computed['stereocentres'] != 1 else ''} to control")
    ev.summary = f"{name or smi}: " + "; ".join(bits) + "."
    ev.uncertainty = (
        "The SA score is a heuristic over fragment frequency in known compounds, "
        "not a route and not evidence that a route exists. A low score on a "
        "molecule nobody has made is a statement about its pieces, not its "
        "synthesis.")
    ev.limitations += [
        "No synthetic route is proposed. This agent reports difficulty, "
        "disconnection count, purchasability and citations, and deliberately "
        "emits no reagents, conditions or operational steps.",
        "Disconnection count comes from BRICS bond types — a structural "
        "observation about where common bond formations could apply, not a plan.",
    ]
    ev.seconds = round(time.time() - t0, 2)
    return ev
