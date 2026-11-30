"""GENERATIVE CHEMISTRY — an adapter framework, and a warning from experience.

The brief says to build a modular framework for integrating open-source
generative models, and explicitly not to assume RDKit provides generative drug
discovery. Both are right, and there is a third thing worth saying plainly.

**The sister platform built a generator and it failed.** `dmta/generate.py` is
parked INCOMPLETE: it produced 46 molecules in 210 seconds and none of them was
lead-like. The known fix was to seed fragment assembly from the programme's own
cores rather than a generic fragment pool. That is the single most relevant
piece of evidence this project has about generative chemistry, and it is why
this module ships an *interface* with no model wired behind it rather than a
generator that produces plausible-looking SMILES.

What is here:

  * a `Generator` protocol every backend implements, declaring its licence,
    what it needs, and whether it can run;
  * adapters for REINVENT 4, SAFE-GPT and f-RAG, each reporting its blocker;
  * one *non-generative* baseline that is honest about what it is — enumerating
    close analogues of a known active by fragment recombination. It invents no
    chemistry; it recombines a molecule's own pieces, and every output is
    checked for validity and novelty against the input.

A baseline that exists only to be beaten has caught real defects in this project
twice. If a generative model cannot beat recombining the starting molecule's own
fragments, that is worth knowing before anyone pays for GPU time.
"""
from __future__ import annotations

import os
import time
from dataclasses import dataclass, field

from . import molecule
from .evidence import Evidence, Grade, Source, Status, new

AGENT = "generative-chemistry"


@dataclass
class Generator:
    key: str
    name: str
    approach: str
    code_licence: str
    weights_licence: str
    commercial_use: str
    repo: str = ""
    env_var: str = ""
    needs_gpu: bool = True
    caveats: tuple[str, ...] = ()

    def available(self) -> tuple[bool, str]:
        if not self.env_var:
            return False, f"{self.name} has no configured route on this machine"
        path = os.environ.get(self.env_var)
        if not path:
            return False, (f"not installed. Clone {self.repo} and set "
                           f"{self.env_var}; verify the WEIGHTS licence separately")
        if not os.path.isdir(path):
            return False, f"{self.env_var}={path!r} is not a directory"
        return True, f"{self.name} found at {path}"

    def to_dict(self) -> dict:
        ok, why = self.available()
        return {"key": self.key, "name": self.name, "approach": self.approach,
                "code_licence": self.code_licence,
                "weights_licence": self.weights_licence,
                "commercial_use": self.commercial_use, "repo": self.repo,
                "needs_gpu": self.needs_gpu, "available": ok, "status": why,
                "caveats": list(self.caveats)}


REGISTRY: dict[str, Generator] = {}


def register(g: Generator) -> Generator:
    REGISTRY[g.key] = g
    return g


register(Generator(
    key="reinvent4", name="REINVENT 4", approach="RL-guided de novo design",
    code_licence="Apache 2.0 (AstraZeneca)",
    weights_licence="priors ship with the repository — verify before redistribution",
    commercial_use="code permits it; confirm prior/weights terms separately",
    repo="https://github.com/MolecularAI/REINVENT4", env_var="REINVENT_DIR",
    caveats=("optimises whatever scoring function you give it, including its "
             "flaws — a generator pointed at an unvalidated predictor will "
             "produce compounds that exploit the predictor",)))

register(Generator(
    key="safe_gpt", name="SAFE-GPT", approach="fragment-constrained generation",
    code_licence="Apache 2.0", weights_licence="verify on the model hub",
    commercial_use="unverified",
    repo="https://github.com/datamol-io/safe", env_var="SAFE_DIR",
    caveats=("fragment-constrained output stays close to its seed by design",)))

register(Generator(
    key="frag_rag", name="f-RAG", approach="retrieval-augmented fragment assembly",
    code_licence="not yet evaluated", weights_licence="not yet evaluated",
    commercial_use="unverified", repo="", env_var="FRAG_RAG_DIR",
    caveats=("not evaluated by this project; listed so the adapter exists",)))


def backends() -> list[dict]:
    return [g.to_dict() for g in REGISTRY.values()]


def analogue_baseline(smiles: str, *, n: int = 12, seed: int = 0) -> Evidence:
    """Recombine a molecule's own fragments. The floor, not a product.

    This is NOT de novo design and is not presented as any. It cuts the input at
    BRICS bonds and reassembles the pieces, so every output is built from the
    starting molecule's own chemistry. Its purpose is to be a baseline a real
    generative model has to beat — on validity, on novelty, and on whatever
    objective matters — before anyone concludes the model added something.
    """
    t0 = time.time()
    ev = new(AGENT, f"what close analogues can be built from {smiles}?")
    kit = molecule._rdkit()
    if kit is None:
        return ev.fail("RDKit is not installed")

    Chem = kit[0]
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ev.fail(f"could not parse {smiles!r}")

    from rdkit.Chem import BRICS
    frags = BRICS.BRICSDecompose(mol)
    if len(frags) < 2:
        ev.empty("the molecule has fewer than two BRICS fragments, so there is "
                 "nothing to recombine")
        ev.value = {"input": smiles, "fragments": len(frags), "analogues": []}
        ev.seconds = round(time.time() - t0, 2)
        return ev

    import random
    rng = random.Random(seed)
    parent = Chem.MolToSmiles(mol)
    seen, out = {parent}, []
    try:
        builder = BRICS.BRICSBuild([Chem.MolFromSmiles(f) for f in frags],
                                   scrambleReagents=True, maxDepth=2)
        for i, cand in enumerate(builder):
            if i > n * 40 or len(out) >= n:
                break
            try:
                cand.UpdatePropertyCache(strict=False)
                Chem.SanitizeMol(cand)
            except Exception:                          # noqa: BLE001
                continue                               # invalid: discarded, counted
            smi = Chem.MolToSmiles(cand)
            if smi in seen:
                continue
            seen.add(smi)
            out.append({"smiles": smi,
                        "tanimoto_to_parent": molecule.similarity(parent, smi)})
    except Exception as exc:                           # noqa: BLE001
        ev.limitations.append(f"fragment assembly stopped early: {type(exc).__name__}")

    ev.value = {"input": parent, "fragments": len(frags),
                "analogues": out, "n_generated": len(out)}
    ev.grade = Grade.HYPOTHESIS          # generated, checked against nothing
    ev.status = Status.OK if out else Status.EMPTY
    ev.summary = (f"{len(out)} valid analogue{'s' if len(out) != 1 else ''} built "
                  f"from {len(frags)} fragments of the input.")
    ev.uncertainty = (
        "These are GENERATED structures, graded hypothesis. Nothing has tested "
        "them for activity, selectivity, stability or synthesisability, and "
        "nothing here says any of them is worth making.")
    ev.limitations += [
        "This is a recombination baseline, not de novo design. It exists to give "
        "a generative model something to beat.",
        "The sister platform's own generator produced 46 molecules of which none "
        "was lead-like, and is parked incomplete. Treat any generative output on "
        "this platform as unvalidated until it passes a known-answer test.",
    ]
    ev.sources.append(Source(db="RDKit BRICS", identifier="fragment recombination",
                             title="Degen et al. BRICS bond rules"))
    ev.seconds = round(time.time() - t0, 2)
    return ev
