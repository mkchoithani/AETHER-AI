"""Tools the architecture calls for that this installation cannot run itself.

Each returns `available: False` with the exact blocker and, where one exists,
the exact route to making it available. None has a fallback that quietly
produces a number: a pipeline whose stages degrade silently is the thing this
platform is built not to be.
"""
from __future__ import annotations

import os
import shutil
import subprocess


CRISPR_GPT_REPO = "https://github.com/cong-lab/crispr-gpt-pub"


def alphafold3(**_) -> dict:
    """AlphaFold 3 — ligand-aware structure prediction.

    Non-commercial research removes the licence barrier. It does not install the
    model: the parameters are granted per applicant, to a named non-commercial
    institution, by application to Google DeepMind. There is no download.

    There is also a reason not to rush it. AlphaFold 3's advantage over the freely
    available AlphaFold 2 models is that it predicts a protein *with a ligand
    bound*, and the only thing this platform would do with that is score a pose.
    Pose scoring failed its validation test four times on experimentally measured
    structures, so a predicted complex would be a better input to a function we
    do not trust. AlphaFold DB (AlphaFold 2 lineage, free, no application) is
    already wired in and is reported rather than scored, for the same reason.
    """
    weights = os.environ.get("AF3_WEIGHTS_DIR")
    have = bool(weights and os.path.isdir(weights))
    return {
        "tool": "AlphaFold 3", "available": have,
        "blocker": None if have else
            "model parameters are granted per non-commercial applicant by Google "
            "DeepMind and cannot be downloaded; set AF3_WEIGHTS_DIR once granted",
        "route": "apply at deepmind.google; the licence permits non-commercial "
                 "research use of the weights and restricts the output too",
        "substitute_in_use": "AlphaFold DB (AlphaFold 2), free, already wired in",
    }


def crispr_gpt(**_) -> dict:
    """CRISPR-GPT — an LLM agent that designs a gene-editing validation experiment.

    Checked rather than assumed, 2026-11-29. The position is more nuanced than
    "no API":

    * The code IS public, at the repository above: 17 Python modules covering
      knockout, base editing, CRISPRa/i and off-target analysis, plus a Gradio
      interface. It is the "light version" the Nature Biomed. Eng. paper names.
    * The FULL system is deliberately withheld. The paper states the authors are
      not releasing all data, code and prompts "because of safety concerns",
      pending US regulation of AI in scientific applications.
    * **There is no LICENSE file in the repository.** Published source with no
      licence is all-rights-reserved by default, so AetherAI must not vendor,
      redistribute or bundle it, non-commercial use notwithstanding. That is a
      legal fact about the repository, not a judgement about the authors.
    * It needs an OpenAI API key and roughly sixteen pip packages.
    * Beta access to the hosted version is by sign-up form, not an API.

    So the integration that is actually available is a *local adapter*: the
    researcher clones the repository themselves, sets their own key, and points
    AETHER_CRISPR_GPT_DIR at it. We detect it and report it; we never ship it.

    And the honest caveat regardless: even fully working, this stage produces a
    protocol, not a result. It ends in a document somebody has to take to a bench.
    """
    path = os.environ.get("AETHER_CRISPR_GPT_DIR")
    installed = bool(path and os.path.isdir(os.path.join(path, "crisprgpt")))
    has_key = bool(os.environ.get("OPENAI_API_KEY"))
    available = installed and has_key

    if available:
        blocker = None
    elif not path:
        blocker = (f"not installed. Clone {CRISPR_GPT_REPO} and set "
                   f"AETHER_CRISPR_GPT_DIR to it. Not bundled here: the repository "
                   f"carries no licence, so redistributing it is not ours to do.")
    elif not installed:
        blocker = f"AETHER_CRISPR_GPT_DIR={path!r} has no crisprgpt/ package in it"
    else:
        blocker = "installed, but OPENAI_API_KEY is not set — it calls OpenAI models"

    return {
        "tool": "CRISPR-GPT", "available": available, "blocker": blocker,
        "repo": CRISPR_GPT_REPO, "licence": "none stated in the repository",
        "installed": installed, "key_present": has_key,
        "produces": "a guide-RNA design and validation protocol — a document, "
                    "not an experimental result",
        "still_needs": "a wet lab to run it, which no software removes",
    }


def status() -> list[dict]:
    return [alphafold3(), crispr_gpt()]
