"""STRUCTURE MODEL ADAPTERS — one interface, many predictors.

The brief asks that a new structure model be addable without rewriting the
application, and the reason is sharper than modularity for its own sake: these
models do not accept the same inputs, do not report confidence in the same
units, and do not share licensing terms. Code that assumes otherwise will be
wrong the first time someone swaps the backend.

So each adapter declares, explicitly:

  * which biomolecular inputs it accepts (protein alone? protein + ligand?
    nucleic acids?) -- AlphaFold 2 cannot do a ligand complex and pretending
    otherwise silently returns the wrong answer;
  * what its confidence number MEANS and its range, because pLDDT, ipTM and a
    predicted affinity are not comparable quantities;
  * its code licence and its WEIGHTS licence, separately, because open code
    with restricted weights is the normal case in this field;
  * whether it is actually runnable on this machine right now.

Only AlphaFold DB is wired to real data here. Every other adapter reports its
blocker rather than a stub result, which is the whole point: an adapter that
quietly returned a placeholder structure would be indistinguishable from one
that worked.
"""
from __future__ import annotations

import os
import shutil
from dataclasses import dataclass, field
from enum import Enum


class InputKind(str, Enum):
    PROTEIN = "protein"                  # single chain or complex of proteins
    PROTEIN_LIGAND = "protein_ligand"    # a small molecule bound
    NUCLEIC = "nucleic"                  # DNA / RNA
    COMPLEX = "complex"                  # mixed biomolecular assembly


@dataclass
class Backend:
    key: str
    name: str
    lineage: str
    accepts: tuple[InputKind, ...]
    confidence_metric: str
    confidence_meaning: str
    confidence_range: tuple[float, float]
    code_licence: str
    weights_licence: str
    commercial_use: str
    repo: str = ""
    notes: str = ""
    caveats: tuple[str, ...] = ()
    env_var: str = ""                    # set this to point at a local install

    def available(self) -> tuple[bool, str]:
        """Overridden per adapter. Default: needs a local install we cannot see."""
        if not self.env_var:
            return False, f"{self.name} has no configured route on this machine"
        path = os.environ.get(self.env_var)
        if not path:
            return False, (f"not installed here. Set {self.env_var} to a local "
                           f"{self.name} checkout ({self.repo})")
        if not os.path.isdir(path):
            return False, f"{self.env_var}={path!r} is not a directory"
        return True, f"{self.name} found at {path}"

    def supports(self, kind: InputKind) -> bool:
        return kind in self.accepts

    def to_dict(self) -> dict:
        ok, why = self.available()
        return {"key": self.key, "name": self.name, "lineage": self.lineage,
                "accepts": [k.value for k in self.accepts],
                "confidence_metric": self.confidence_metric,
                "confidence_meaning": self.confidence_meaning,
                "code_licence": self.code_licence,
                "weights_licence": self.weights_licence,
                "commercial_use": self.commercial_use,
                "repo": self.repo, "available": ok, "status": why,
                "caveats": list(self.caveats), "notes": self.notes}


class AlphaFoldDB(Backend):
    """Precomputed AlphaFold 2 models. The only backend live here."""

    def available(self) -> tuple[bool, str]:
        return True, "public REST API, no installation required"


class GatedBackend(Backend):
    """A backend whose blocker is licensing or weights rather than a path."""
    blocker: str = ""

    def available(self) -> tuple[bool, str]:
        if self.env_var and os.environ.get(self.env_var) \
                and os.path.isdir(os.environ[self.env_var]):
            return True, f"local install at {os.environ[self.env_var]}"
        return False, self.blocker or "not available on this machine"


def _gated(blocker: str, **kw) -> GatedBackend:
    b = GatedBackend(**kw)
    b.blocker = blocker
    return b


REGISTRY: dict[str, Backend] = {}


def register(b: Backend) -> Backend:
    REGISTRY[b.key] = b
    return b


register(AlphaFoldDB(
    key="alphafold_db", name="AlphaFold DB", lineage="AlphaFold 2",
    accepts=(InputKind.PROTEIN,),
    confidence_metric="pLDDT",
    confidence_meaning="per-residue confidence in the local structure, 0-100; "
                       "above 90 is very high, below 50 usually means disordered",
    confidence_range=(0.0, 100.0),
    code_licence="Apache 2.0 (AlphaFold 2)",
    weights_licence="CC BY 4.0 — verified 2026-11-30 from the AlphaFold DB terms; "
                    "attribution required",
    commercial_use="permitted with attribution",
    repo="https://alphafold.ebi.ac.uk/",
    notes="Precomputed for most of UniProt. No ligands, no nucleic acids.",
    caveats=("single chains only — a complex is not what this predicts",
             "a confident fold is not a confident binding site")))

register(_gated(
    "model parameters are granted per non-commercial applicant by Google DeepMind "
    "and cannot be downloaded; set AF3_WEIGHTS_DIR once granted",
    key="alphafold3", name="AlphaFold 3", lineage="AlphaFold 3",
    accepts=(InputKind.PROTEIN, InputKind.PROTEIN_LIGAND, InputKind.NUCLEIC,
             InputKind.COMPLEX),
    confidence_metric="pLDDT + ipTM",
    confidence_meaning="per-residue confidence plus an interface score for "
                       "complexes; ipTM above 0.8 is usually a reliable interface",
    confidence_range=(0.0, 100.0),
    code_licence="CC BY-NC-SA 4.0", weights_licence="non-commercial, granted by application",
    commercial_use="NOT permitted without a separate agreement",
    repo="https://github.com/google-deepmind/alphafold3", env_var="AF3_WEIGHTS_DIR",
    caveats=("output is licence-restricted too, not only the weights",)))

register(_gated(
    "not installed. Clone the repository and set BOLTZ_DIR. Licensing is NOT the "
    "blocker: code and weights are both MIT. The blockers are GPU compute and the "
    "fact that no known-answer test has been run against it here",
    key="boltz2", name="Boltz-2", lineage="Boltz",
    accepts=(InputKind.PROTEIN, InputKind.PROTEIN_LIGAND, InputKind.NUCLEIC,
             InputKind.COMPLEX),
    confidence_metric="confidence score + predicted affinity",
    confidence_meaning="structure confidence, plus a binding-affinity estimate",
    confidence_range=(0.0, 1.0),
    code_licence="MIT",
    weights_licence="MIT — verified 2026-11-30 from the repository README",
    commercial_use="permitted: the authors state code and weights are both MIT, "
                   "freely usable for academic and commercial purposes",
    repo="https://github.com/jwohlwend/boltz", env_var="BOLTZ_DIR",
    caveats=(
        "AFFINITY OUTPUT IS NOT TRUSTED HERE. Boe et al., Digital Discovery 2026, "
        "5, 5001 report its affinity predictions are insensitive to pose quality "
        "and to mutation of key pocket residues, and degrade only slightly when "
        "pose information is ablated entirely; a LIT-PCBA-derived benchmark found "
        "it unable to pair active compounds to the correct target. Structure "
        "prediction may be sound; the affinity number must pass a known-answer "
        "test before it is used for anything.",)))

register(_gated(
    "not installed. Clone the repository and set CHAI_DIR. Licensing is NOT the "
    "blocker: code and weights are Apache 2.0. The blockers are GPU compute and "
    "validation",
    key="chai1", name="Chai-1", lineage="Chai",
    accepts=(InputKind.PROTEIN, InputKind.PROTEIN_LIGAND, InputKind.COMPLEX),
    confidence_metric="per-token confidence",
    confidence_meaning="model-reported confidence; semantics differ from pLDDT",
    confidence_range=(0.0, 1.0),
    code_licence="Apache 2.0",
    weights_licence="Apache 2.0 — verified 2026-11-30; the README states the "
                    "licence covers both code and model weights",
    commercial_use="permitted",
    repo="https://github.com/chaidiscovery/chai-lab", env_var="CHAI_DIR",
    caveats=("licence verified; accuracy on this platform's targets is not — no "
             "known-answer test has been run against it here",)))

register(_gated(
    "not installed. Clone the repository and set PROTENIX_DIR. Licensing is NOT "
    "the blocker: code and weights are Apache 2.0. The blockers are GPU compute "
    "and validation",
    key="protenix", name="Protenix", lineage="AlphaFold 3-style",
    accepts=(InputKind.PROTEIN, InputKind.PROTEIN_LIGAND, InputKind.NUCLEIC,
             InputKind.COMPLEX),
    confidence_metric="pLDDT-style",
    confidence_meaning="per-residue confidence, AlphaFold 3-style reimplementation",
    confidence_range=(0.0, 100.0),
    code_licence="Apache 2.0",
    weights_licence="Apache 2.0 — verified 2026-11-30; the README states the "
                    "project including model parameters is Apache 2.0",
    commercial_use="permitted",
    repo="https://github.com/bytedance/Protenix", env_var="PROTENIX_DIR",
    caveats=("an open reimplementation; agreement with AlphaFold 3 is not assumed",
             "accuracy on this platform's targets is untested here",)))

register(_gated(
    "not installed. Clone the repository and set ESM_DIR",
    key="esmfold", name="ESMFold", lineage="ESM",
    accepts=(InputKind.PROTEIN,),
    confidence_metric="pLDDT",
    confidence_meaning="per-residue confidence, same scale as AlphaFold 2",
    confidence_range=(0.0, 100.0),
    code_licence="MIT (code) — verify at the repository",
    weights_licence="verify separately; some ESM weights are non-commercial",
    commercial_use="unverified — weights and code differ",
    repo="https://github.com/facebookresearch/esm", env_var="ESM_DIR",
    caveats=("single-sequence; faster than AlphaFold 2 and generally less accurate "
             "on targets with few homologues",)))


def select(kind: InputKind = InputKind.PROTEIN,
           prefer: str | None = None) -> tuple[Backend | None, list[dict]]:
    """Pick the best AVAILABLE backend for this input kind.

    Returns the backend and the full considered list, so the interface can show
    what was rejected and why rather than presenting one silent choice.
    """
    considered = []
    chosen = None
    for b in REGISTRY.values():
        ok, why = b.available()
        fits = b.supports(kind)
        considered.append({**b.to_dict(), "supports_this_input": fits})
        if chosen is None and ok and fits and (prefer is None or b.key == prefer):
            chosen = b
    if chosen is None and prefer:            # preference unavailable: fall back
        return select(kind, prefer=None)
    return chosen, considered


def capability_matrix() -> list[dict]:
    """Every backend, what it accepts, and whether it can run here."""
    return [b.to_dict() for b in REGISTRY.values()]
