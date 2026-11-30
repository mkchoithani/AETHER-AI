"""ADMET INTELLIGENCE AGENT — computed liabilities, and what they are not.

The brief's instruction here is the important one: *do not represent
computational toxicity predictions as proof of safety.* This agent is built so
that is structurally impossible rather than merely discouraged.

Three things it reports, kept apart:

  * **Structural alerts** (PAINS, Brenk, NIH, ZINC) — published SMARTS patterns
    for substructures associated with assay interference or known liabilities.
    A match is a flag to look at, not a verdict. Many approved drugs match one.
  * **Computed physicochemistry** — rule-of-five style ranges and QED. Models
    of behaviour, never measurements.
  * **What this platform actually measured** — the sister project tested its own
    model on two ADME endpoints and it PASSED on logD and FAILED on solubility.
    That result is carried here, because it is the only line on this page backed
    by an experiment, and it is a warning about trusting the rest.

There is no predicted LD50, no hERG probability, no "safe" or "unsafe". Those
require models this project has not validated, and an unvalidated number with a
unit attached is the most believable wrong thing a tool can emit.
"""
from __future__ import annotations

import time

from . import molecule
from .evidence import Evidence, Grade, Source, Status, new

AGENT = "admet-intelligence"

CATALOGS = ("PAINS", "BRENK", "NIH", "ZINC")

ALERT_MEANING = {
    "PAINS": "pan-assay interference: substructures that produce hits in many "
             "unrelated assays, often by mechanisms other than binding",
    "BRENK": "substructures Brenk et al. flagged as unsuitable for lead "
             "discovery — reactive, metabolically labile or toxicophoric",
    "NIH": "substructures the NIH screening collection filters out",
    "ZINC": "substructures excluded from ZINC's drug-like subsets",
}

# Ranges from Lipinski, Veber and Egan, as published, for ORAL small molecules.
# Reported as context, never applied as a gate: this platform measured what
# happens when oral drug-likeness is used to score every class.
ORAL_RANGES = {
    "mw": (0, 500, "Lipinski"),
    "clogp": (-0.4, 5.0, "Lipinski / Egan"),
    "tpsa": (0, 140, "Veber / Egan"),
    "hbd": (0, 5, "Lipinski"),
    "hba": (0, 10, "Lipinski"),
    "rotatable_bonds": (0, 10, "Veber"),
}

# From the sister platform's own measurement (RESULTS.md section 18). The only
# experimentally grounded statement on this page.
MEASURED_HERE = {
    "logd": {"verdict": "passed", "detail":
             "a model on this platform predicted logD at rho 0.757 on held-out "
             "scaffolds, against 0.219 for computed cLogP alone"},
    "solubility": {"verdict": "failed", "detail":
                   "the same model tied a twelve-descriptor ridge on ranking and "
                   "lost on error (MAE 1.053 vs 0.731); the ridge ships instead"},
}


def _catalog(name: str):
    from rdkit.Chem import FilterCatalog
    from rdkit.Chem.FilterCatalog import FilterCatalogParams
    params = FilterCatalogParams()
    params.AddCatalog(getattr(FilterCatalogParams.FilterCatalogs, name))
    return FilterCatalog.FilterCatalog(params)


def assess(smiles: str | None = None, *, name: str | None = None,
           refresh: bool = False) -> Evidence:
    """Structural alerts and property ranges for one compound."""
    t0 = time.time()
    ev = new(AGENT, f"what liabilities are visible in {name or smiles}?")

    kit = molecule._rdkit()
    if kit is None:
        return ev.fail("RDKit is not installed; no structural assessment is possible")

    base = molecule.describe(smiles, name=name, refresh=refresh)
    if not base.usable:
        ev.status = base.status
        ev.summary = base.summary
        ev.seconds = round(time.time() - t0, 2)
        return ev

    computed = base.value.get("computed") or {}
    smi = computed.get("canonical_smiles") or smiles
    Chem = kit[0]
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return ev.fail(f"could not parse {smi!r}")

    # ---- structural alerts --------------------------------------------------
    alerts: dict[str, list[str]] = {}
    for cat in CATALOGS:
        try:
            c = _catalog(cat)
        except Exception as exc:                       # noqa: BLE001
            ev.limitations.append(f"{cat} catalog unavailable ({type(exc).__name__})")
            continue
        hits = [e.GetDescription() for e in c.GetMatches(mol)]
        if hits:
            alerts[cat] = sorted(set(hits))[:6]

    # ---- oral-range context -------------------------------------------------
    outside = {}
    for prop, (lo, hi, rule) in ORAL_RANGES.items():
        v = computed.get(prop)
        if v is None:
            continue
        if v < lo or v > hi:
            outside[prop] = {"value": v, "range": [lo, hi], "rule": rule}

    from rdkit.Chem import Descriptors
    qed = round(Descriptors.qed(mol), 3)

    ev.value = {
        "name": name, "smiles": smi,
        "alerts": alerts,
        "alert_meanings": {k: ALERT_MEANING[k] for k in alerts},
        "n_alerts": sum(len(v) for v in alerts.values()),
        "outside_oral_ranges": outside,
        "qed": qed,
        "computed": computed,
        "measured_on_this_platform": MEASURED_HERE,
    }
    ev.grade = Grade.PREDICTED
    ev.status = Status.OK
    ev.summary = _summarise(name or smi, alerts, outside, qed)
    ev.uncertainty = (
        "Everything above is a STRUCTURAL OBSERVATION or a computed property. "
        "None of it is a toxicity measurement, and none of it establishes that a "
        "compound is safe. A clean alert profile means no catalogued substructure "
        "matched, which is not the same as no liability.")
    ev.limitations += [
        "Structural alerts are published SMARTS patterns, not assay results. "
        "Approved drugs match them: a flag is a reason to look, never a reason "
        "to reject on its own.",
        "Oral-range rules describe ORAL small molecules. This platform measured "
        "that applying them across classes marks down approved antibacterials.",
        "No ADMET endpoint is PREDICTED here. On the two this project did test, "
        "a model passed on logD and failed on solubility — which is the reason "
        "unvalidated predictions are not offered.",
    ]
    ev.sources.append(Source(
        db="RDKit FilterCatalog", identifier="PAINS/BRENK/NIH/ZINC",
        title="published structural alert catalogues"))
    ev.seconds = round(time.time() - t0, 2)
    return ev


def _summarise(label, alerts, outside, qed) -> str:
    n = sum(len(v) for v in alerts.values())
    bits = [f"{label}: QED {qed}"]
    if n:
        bits.append(f"{n} structural alert{'s' if n != 1 else ''} across "
                    f"{', '.join(alerts)}")
    else:
        bits.append("no catalogued structural alerts matched")
    if outside:
        bits.append(f"outside published oral ranges on {', '.join(outside)}")
    else:
        bits.append("within published oral ranges")
    return "; ".join(bits) + "."
