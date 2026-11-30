"""The Hara Vara bridge — what replaces "PostEra / other chemistry tools".

WHAT HARA VARA CAN HONESTLY DO HERE, AND WHAT IT CANNOT

The architecture diagram puts a chemistry tool at the point where a target becomes
a molecule. Hara Vara cannot do that step and we should not pretend otherwise:
`dmta/generate.py` is parked INCOMPLETE, and nothing this platform has ever
selected has been synthesised (RESULTS.md, every section).

What it *can* do is the question that comes immediately before, and that the
diagram skips: **is this target workable at all?** `dmta.evaluate.evaluate_dataset`
answers it on real measured data — can a model learn this target's structure-
activity relationship, does it survive a scaffold split, is its uncertainty
calibrated, and would the loop have beaten random screening. That is not a
consolation prize. A target-selection pipeline that hands a chemist a target no
model can learn has failed, and nothing upstream of this module would notice.

So in AetherAI, Hara Vara is the **tractability examiner**, not the molecule
designer. It is the only stage in the pipeline that touches measured experimental
outcomes rather than published assertions.
"""
from __future__ import annotations

import os
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path

from . import sources

CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
MIN_COMPOUNDS = 120          # below this, evaluate_dataset's splits are noise


@dataclass
class Tractability:
    symbol: str
    chembl_id: str | None
    n_compounds: int
    verdict: str
    detail: dict
    ran: bool

    def line(self) -> str:
        if not self.ran:
            return f"{self.symbol}: {self.verdict}"
        return (f"{self.symbol} ({self.chembl_id}, {self.n_compounds} compounds): "
                f"{self.verdict}")


def chembl_target_for(symbol: str, uniprot: str | None, refresh: bool = False) -> str | None:
    """Gene symbol to a single-protein human ChEMBL target.

    Prefers the UniProt accession, because gene-symbol search returns protein
    families and complexes whose activity data is not the target's own.
    """
    if uniprot:
        q = urllib.parse.urlencode({"target_components__accession": uniprot,
                                    "organism": "Homo sapiens", "format": "json"})
        out = sources._get(f"{CHEMBL}/target.json?{q}", kind="chembl_target",
                           key=f"acc:{uniprot}", refresh=refresh)
        for t in out.get("targets", []):
            if t.get("target_type") == "SINGLE PROTEIN":
                return t["target_chembl_id"]
    q = urllib.parse.urlencode({"pref_name__icontains": symbol,
                                "organism": "Homo sapiens", "format": "json"})
    out = sources._get(f"{CHEMBL}/target.json?{q}", kind="chembl_target",
                       key=f"sym:{symbol}", refresh=refresh)
    for t in out.get("targets", []):
        if t.get("target_type") == "SINGLE PROTEIN":
            return t["target_chembl_id"]
    return None


def _find_haravara() -> str | None:
    """Locate a Hara Vara checkout without requiring the user to set PYTHONPATH.

    Looks where a researcher would plausibly have put it: an explicit env var
    first, then a sibling or parent of this repository. AetherAI does not vendor
    it -- it is a separate project with its own tests and published results --
    but requiring an environment variable to use a checkout sitting next door is
    friction with no safety benefit.
    """
    import sys
    here = Path(__file__).resolve().parent.parent
    candidates = []
    env = os.environ.get("AETHER_HARAVARA_DIR")
    if env:
        candidates.append(Path(env))
    candidates += [here.parent, here.parent / "DrugDiscoveryPlatform",
                   here / "..", Path.cwd(), Path.cwd().parent]
    for c in candidates:
        try:
            if (c / "dmta" / "evaluate.py").is_file():
                root = str(c.resolve())
                if root not in sys.path:
                    sys.path.insert(0, root)
                return root
        except OSError:
            continue
    return None


def available() -> tuple[bool, str]:
    """Is Hara Vara importable? Reported, never silently skipped.

    AETHER-AI does not vendor Hara Vara: it is a separate platform with its own
    repository, test suite and published results. Without it the pipeline still
    runs and still produces a shortlist -- it simply cannot tell you whether any
    of those targets is workable, which is the one stage grounded in measurement
    rather than in somebody's published assertion. The report says so in those
    words rather than omitting the section.
    """
    _find_haravara()
    try:
        import dmta.evaluate  # noqa: F401
        import dmta.chembl    # noqa: F401
    except Exception as exc:  # noqa: BLE001
        return False, (f"Hara Vara (the `dmta` package) is not importable: "
                       f"{type(exc).__name__}. Install it alongside this repository; "
                       f"see README 'Installing the tractability stage'.")
    return True, "Hara Vara available"


def examine(symbol: str, uniprot: str | None = None, *, limit: int = 4000,
            refresh: bool = False) -> Tractability:
    """Run Hara Vara's examiner on whatever measured data exists for this target."""
    ok, why = available()
    if not ok:
        return Tractability(symbol, None, 0, why, {}, ran=False)
    try:
        chembl_id = chembl_target_for(symbol, uniprot, refresh=refresh)
    except sources.SourceError as exc:
        # ChEMBL was observed returning intermittent HTTP 500s on 2026-11-29 for
        # queries that had succeeded minutes earlier. One flaky source should
        # degrade this stage, not end the run -- and the report must say the
        # lookup failed rather than show an empty tractability section, which a
        # reader would take as "we checked and there is nothing there".
        return Tractability(symbol, None, 0,
                            f"could not reach ChEMBL to examine this target ({exc})",
                            {}, ran=False)
    if chembl_id is None:
        return Tractability(symbol, None, 0, "no single-protein ChEMBL target — "
                            "cannot be examined on measured data", {}, ran=False)

    from dmta.chembl import load_compounds, dataset_summary

    try:
        compounds = load_compounds(chembl_id, limit=limit)
    except Exception as exc:                        # noqa: BLE001 - reported, not hidden
        return Tractability(symbol, chembl_id, 0,
                            f"ChEMBL fetch failed: {type(exc).__name__}", {}, ran=False)

    n = len(compounds)
    if n < MIN_COMPOUNDS:
        return Tractability(symbol, chembl_id, n,
                            f"only {n} measured compounds — below the {MIN_COMPOUNDS} "
                            "needed for a split to mean anything", {}, ran=False)

    from dmta.evaluate import run_splits, verdict as dmta_verdict

    splits = run_splits(compounds)
    summary = dataset_summary(compounds)
    scaffold = splits.get("scaffold", {})
    time_split = splits.get("time", {})
    # the key is "spearman"; dmta.validate.regression_metrics names it that, and a
    # .get("rho") here would return None on every target and read as "unscorable"
    rho_s = scaffold.get("spearman")
    rho_t = time_split.get("spearman")

    if rho_s is None:
        line = "the model could not be scored on a scaffold split"
    elif rho_s >= 0.5:
        line = f"learnable — scaffold rho {rho_s:.2f}"
    elif rho_s >= 0.3:
        line = f"weak — scaffold rho {rho_s:.2f}"
    else:
        line = f"not learnable from this data — scaffold rho {rho_s:.2f}"
    if rho_t is not None:
        line += f", time-split rho {rho_t:.2f}"

    return Tractability(symbol, chembl_id, n, line,
                        {"splits": {k: {m: v for m, v in d.items()
                                        if m in ("spearman", "mae", "n_test",
                                                 "sigma_error_spearman", "error")}
                                    for k, d in splits.items() if isinstance(d, dict)},
                         "summary": summary}, ran=True)
