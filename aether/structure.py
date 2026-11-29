"""STRUCTURE AI — what 3D model exists for a target, and what it is worth.

Reported, never scored. The platform this one borrows its chemistry stage from
tested docking four times against *experimentally measured* structures and
rejected it every time. A predicted structure is a guess at the same input, so
wiring it into a score would buy a better input to a function that failed.

When that changes -- when a structure-based score passes a known-answer test --
this module gains a scoring function and says so. Until then it returns a link.
"""
from __future__ import annotations

from . import sources


def structure_for(uniprot: str | None, refresh: bool = False) -> dict:
    if not uniprot:
        return {"available": False, "reason": "no SwissProt accession for this target"}
    try:
        entry = sources.alphafold_entry(uniprot, refresh=refresh)
    except sources.SourceError as exc:
        return {"available": False, "reason": f"structure lookup failed: {exc}"}
    if entry is None:
        return {"available": False, "uniprot": uniprot,
                "reason": "no predicted model published for this protein"}
    return {"available": True, "uniprot": uniprot, "source": "AlphaFold DB",
            "lineage": "AlphaFold 2", "entry": entry.get("entryId"),
            "version": entry.get("latestVersion"), "pdb_url": entry.get("pdbUrl"),
            "scored": False,
            "note": "reported, not scored — docking failed its known-answer test"}
