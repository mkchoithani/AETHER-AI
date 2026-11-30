"""STRUCTURE INTELLIGENCE AGENT — a backend-agnostic structure lookup.

Chooses an available backend for the input kind, records which one answered and
what its confidence number means, and returns an Evidence record like every
other agent. The agent does not know how any particular model works; that is
what `backends.py` is for, and it is why adding Boltz-2 or Protenix later is a
file rather than a rewrite.

Still reported, never scored. Pose scoring failed its known-answer test four
times on experimentally measured structures, so a predicted structure feeds no
ranking here.
"""
from __future__ import annotations

import time

from . import backends, sources
from .backends import InputKind
from .evidence import Evidence, Grade, Source, Status, new

AGENT = "structure-intelligence"


def structure_for(uniprot: str | None, *, kind: InputKind = InputKind.PROTEIN,
                  prefer: str | None = None, refresh: bool = False) -> dict:
    """Backwards-compatible dict the interface already reads."""
    return as_evidence(uniprot, kind=kind, prefer=prefer, refresh=refresh).value or {
        "available": False, "reason": "no structure"}


def as_evidence(uniprot: str | None, *, kind: InputKind = InputKind.PROTEIN,
                prefer: str | None = None, refresh: bool = False) -> Evidence:
    t0 = time.time()
    ev = new(AGENT, f"what predicted structure exists for {uniprot or 'this target'}?")
    backend, considered = backends.select(kind, prefer=prefer)
    ev.value = {"available": False, "backends_considered": considered}

    if backend is None:
        ev.empty(f"no installed backend accepts a {kind.value} input. "
                 f"{len(considered)} adapters are registered; none is runnable here.")
        ev.limitations.append(
            "Adapters for AlphaFold 3, Boltz-2, Chai-1, Protenix and ESMFold exist "
            "and declare their blockers; see LICENSES.md.")
        ev.seconds = round(time.time() - t0, 2)
        return ev

    ev.model, ev.model_version = backend.name, backend.lineage

    if not uniprot:
        ev.value.update({"available": False,
                         "reason": "no SwissProt accession for this target",
                         "backend": backend.to_dict()})
        ev.empty("no accession to look a structure up with")
        ev.seconds = round(time.time() - t0, 2)
        return ev

    try:
        entry = sources.alphafold_entry(uniprot, refresh=refresh)
    except sources.SourceError as exc:
        return ev.fail(f"{backend.name} lookup failed: {exc}")

    if entry is None:
        ev.value.update({"available": False, "uniprot": uniprot,
                         "reason": "no predicted model published for this protein",
                         "backend": backend.to_dict()})
        ev.empty(f"{backend.name} has no model for {uniprot}")
        ev.seconds = round(time.time() - t0, 2)
        return ev

    ev.value.update({
        "available": True, "uniprot": uniprot, "source": backend.name,
        "lineage": backend.lineage, "entry": entry.get("entryId"),
        "version": entry.get("latestVersion"), "pdb_url": entry.get("pdbUrl"),
        "scored": False, "backend": backend.to_dict(),
        "confidence_metric": backend.confidence_metric,
        "confidence_meaning": backend.confidence_meaning,
        "note": "reported, not scored — pose scoring failed its known-answer test",
    })
    ev.sources.append(Source(
        db=backend.name, identifier=entry.get("entryId", uniprot),
        url=f"https://alphafold.ebi.ac.uk/entry/{uniprot}",
        version=str(entry.get("latestVersion", ""))))
    ev.grade = Grade.PREDICTED           # never PUBLISHED: no experiment behind it
    ev.summary = (f"{backend.name} ({backend.lineage}) has a predicted model for "
                  f"{uniprot}, confidence reported as {backend.confidence_metric}.")
    ev.uncertainty = backend.confidence_meaning
    ev.limitations = list(backend.caveats) + [
        "A predicted structure is a model, not a measurement, and is not used to "
        "rank anything in this platform."]
    ev.status = Status.OK
    ev.seconds = round(time.time() - t0, 2)
    return ev
