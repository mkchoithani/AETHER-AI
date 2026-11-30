"""CHEMISTRY LANDSCAPE AGENT — what has already been made against this target.

This is where the molecular agent finally has something real to characterise.
Open Targets knows which compounds hit a target and how far each one got, so
for any target the platform can answer the question a chemist asks first:
**has anyone drugged this, and what did the chemistry look like?**

It also replaces a guess with an assessment. `gene.tractability_note` reads
domain names and offers a sentence about protein class; that is a heuristic, and
a crude one — it once called CARD14 a kinase target. Open Targets publishes
curated tractability buckets per modality, assembled from structures, ligands
and precedent. Where both exist, the curated assessment is reported and the
heuristic is not.
"""
from __future__ import annotations

import time

from . import admet, molecule, retrosynthesis, sources
from .evidence import Evidence, Grade, Source, Status, new

AGENT = "chemistry-landscape"

MODALITY = {"SM": "small molecule", "AB": "antibody", "PR": "PROTAC / degrader",
            "OC": "other clinical modality"}

# Buckets that mean a target is genuinely precedented, as opposed to merely
# predicted to be approachable.
STRONG_EVIDENCE = {"Approved Drug", "Advanced Clinical", "Phase 1 Clinical",
                   "Structure with Ligand", "High-Quality Ligand"}

PHASE_ORDER = {"APPROVAL": 5, "PHASE_4": 4, "PHASE_3": 3, "PHASE_2_3": 3,
               "PHASE_2": 2, "PHASE_1_2": 1, "PHASE_1": 1, "EARLY_PHASE_1": 1}


def landscape(symbol: str, ensembl_id: str, *, characterise: int = 3,
              enrich: bool = True, enrich_top: int = 2,
              refresh: bool = False) -> Evidence:
    """Tractability and the compounds already made against this target."""
    t0 = time.time()
    ev = new(AGENT, f"what chemistry already exists against {symbol}?")

    q = f'''{{ target(ensemblId:"{ensembl_id}"){{ approvedSymbol
      tractability{{ label modality value }}
      drugAndClinicalCandidates{{ count rows{{ maxClinicalStage
        drug{{ id name drugType maximumClinicalStage }} }} }} }} }}'''
    try:
        data = sources.graphql(q, refresh=refresh)
    except sources.SourceError as exc:
        return ev.fail(f"tractability lookup failed for {symbol}: {exc}")

    target = data.get("target")
    if not target:
        return ev.empty(f"no target record for {ensembl_id}")

    # ---- curated tractability, by modality ---------------------------------
    buckets: dict[str, list[str]] = {}
    for row in target.get("tractability") or []:
        if row.get("value"):
            buckets.setdefault(row["modality"], []).append(row["label"])
    precedented = {m: sorted(set(b) & STRONG_EVIDENCE) for m, b in buckets.items()}
    precedented = {m: v for m, v in precedented.items() if v}

    # ---- compounds already made --------------------------------------------
    rows = (target.get("drugAndClinicalCandidates") or {}).get("rows") or []
    drugs: dict[str, dict] = {}
    for row in rows:
        d = row.get("drug") or {}
        name = d.get("name")
        if not name:
            continue
        stage = row.get("maxClinicalStage") or d.get("maximumClinicalStage") or ""
        prev = drugs.get(name)
        if prev and PHASE_ORDER.get(stage, 0) <= PHASE_ORDER.get(prev["stage"], 0):
            continue
        drugs[name] = {"name": name, "chembl_id": d.get("id"),
                       "type": d.get("drugType"), "stage": stage,
                       "phase_rank": PHASE_ORDER.get(stage, 0)}
    ordered = sorted(drugs.values(), key=lambda x: -x["phase_rank"])

    # ---- characterise the most advanced small molecules --------------------
    done = 0
    for d in ordered:
        if done >= characterise or d["type"] != "Small molecule":
            continue
        rec = molecule.describe(name=d["name"], refresh=refresh)
        if rec.usable and rec.value.get("computed"):
            c = rec.value["computed"]
            d["properties"] = {k: c[k] for k in
                               ("formula", "mw", "clogp", "tpsa", "hbd", "hba",
                                "rotatable_bonds", "fraction_csp3", "stereocentres")}
            d["lipinski_breaches"] = rec.value.get("lipinski_breaches", [])
            d["smiles"] = c["canonical_smiles"]
            done += 1
        elif rec.status is Status.FAILED:
            d["properties_error"] = rec.summary

    # ---- liabilities and make-ability for the ones we characterised --------
    #
    # Bounded, and bounded on purpose. Enriching every characterised compound
    # took a ten-target page load to 80 seconds, which is not a usable
    # interface. The most advanced compounds are the informative ones; the
    # eighth-ranked candidate does not change what a reader concludes.
    if enrich:
        for d in ordered[:enrich_top]:
            if not d.get("properties"):
                continue
            # Pass the SMILES we already have and NOT the name. Passing both
            # makes each agent re-resolve the compound through PubChem, so a
            # four-compound target cost eight extra network round trips to
            # re-derive a structure already in hand.
            a = admet.assess(d.get("smiles"), refresh=refresh)
            if a.usable:
                d["admet"] = {"qed": a.value["qed"], "alerts": a.value["alerts"],
                              "n_alerts": a.value["n_alerts"],
                              "outside_oral_ranges": list(a.value["outside_oral_ranges"])}
            f = retrosynthesis.feasibility(d.get("smiles"),
                                           with_literature=False, refresh=refresh)
            if f.usable:
                d["synthesis"] = {"sa_score": f.value["sa_score"],
                                  "difficulty": f.value["difficulty"],
                                  "disconnections": f.value["plausible_disconnections"]}

    characterised = [d for d in ordered if d.get("properties")]
    space = _chemical_space(characterised)

    ev.value = {"symbol": symbol, "tractability": buckets,
                "precedented": precedented,
                "n_candidates": (target.get("drugAndClinicalCandidates") or {}).get("count", 0),
                "drugs": ordered[:12], "characterised": len(characterised),
                "chemical_space": space}
    ev.sources.append(Source(
        db="Open Targets", identifier=ensembl_id,
        url=f"https://platform.opentargets.org/target/{ensembl_id}",
        title=f"{symbol} tractability and known drugs"))
    for d in characterised:
        ev.sources.append(Source(db="PubChem", identifier=d["name"],
                                 title=f"{d['name']} properties"))

    ev.grade = Grade.PUBLISHED if ordered else Grade.AGGREGATED
    ev.summary = _summarise(symbol, precedented, ordered, space)
    ev.uncertainty = (
        "Tractability buckets are a curated assessment of whether a target looks "
        "approachable, not a prediction that a given compound will work. Compound "
        "properties below are COMPUTED from structure, not measured.")
    ev.limitations.append(
        "A target with approved drugs is precedented, which is the opposite of "
        "novel. Read this beside the blind score, which deliberately excludes "
        "exactly this evidence.")
    if not ordered:
        ev.limitations.append(
            "No clinical candidate is recorded. That is a real gap for this target "
            "and not a lookup failure — but absence of precedent is weak evidence "
            "either way.")
    ev.status = Status.OK
    ev.seconds = round(time.time() - t0, 2)
    return ev


def _chemical_space(drugs: list[dict]) -> dict | None:
    """What the chemistry that works here actually looks like."""
    props = [d["properties"] for d in drugs if d.get("properties")]
    if not props:
        return None
    def rng(k):
        vals = [p[k] for p in props if p.get(k) is not None]
        return {"min": min(vals), "max": max(vals),
                "mean": round(sum(vals) / len(vals), 2)} if vals else None
    return {"n": len(props), "mw": rng("mw"), "clogp": rng("clogp"),
            "tpsa": rng("tpsa"), "rotatable_bonds": rng("rotatable_bonds"),
            "fraction_csp3": rng("fraction_csp3")}


def _summarise(symbol, precedented, drugs, space) -> str:
    bits = []
    if precedented:
        mods = ", ".join(f"{MODALITY.get(m, m)} ({', '.join(v[:2])})"
                         for m, v in precedented.items())
        bits.append(f"{symbol} is precedented for {mods}")
    else:
        bits.append(f"{symbol} has no strong tractability evidence in any modality")
    approved = [d["name"] for d in drugs if d["phase_rank"] >= 4]
    if approved:
        bits.append(f"{len(approved)} approved or Phase 4 compound(s): "
                    f"{', '.join(approved[:3])}")
    elif drugs:
        bits.append(f"{len(drugs)} clinical candidate(s), none approved")
    if space:
        bits.append(f"the {space['n']} characterised span MW "
                    f"{space['mw']['min']:.0f}–{space['mw']['max']:.0f} and cLogP "
                    f"{space['clogp']['min']:.1f}–{space['clogp']['max']:.1f}")
    return "; ".join(bits) + "."
