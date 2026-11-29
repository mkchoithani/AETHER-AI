#!/usr/bin/env python3
"""Does AetherAI's target shortlist contain targets that actually became drugs?

THE KNOWN ANSWER
----------------
For a disease, Open Targets lists the drugs that reached a clinical phase and the
targets their mechanisms of action hit. Those targets are the answer sheet: a
pipeline worth running should rank them above the rest of the genome.

THE LEAK, WHICH IS THE WHOLE DESIGN PROBLEM
-------------------------------------------
Open Targets' published association score folds in a `clinical` channel that is
computed FROM those same drugs. Ranking on it and then scoring against known drugs
grades the pipeline on the answer sheet. It would score beautifully and mean
nothing. So the ranking under test drops every drug-derived channel, and the
published score is carried alongside as the arm that is allowed to cheat --
because the size of the gap between them is the measurement of how much of Open
Targets' apparent skill is circular.

ARMS
----
  blind       AetherAI's score, drug-derived channels removed   <- the honest arm
  published   Open Targets' score as returned                    <- sees the answer
  literature  rank by PubMed hits for the target-disease pair     <- popularity
  random      shuffle                                             <- the floor

A floor arm that exists purely to be beaten has caught two real defects in this
project already (RESULTS sections 18 and 21), so it is here too.

METRIC
------
Hit rate in the top k, and the rank of the first true target. Bootstrapped over
DISEASES, not over targets: the diseases are the independent units, and
resampling targets within a disease would quote an interval far tighter than the
evidence supports.
"""
from __future__ import annotations

import json
import random
import statistics as st
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

from aether import agents, sources

RESAMPLES = 4000
TOP_K = (5, 10, 20)
SHORTLIST = 60
MIN_PHASE = 3          # reached phase 3 or launched: a real answer, not a hope
SEED = 0

# Diseases named before any result was seen, so the set cannot be tuned to the
# outcome. IDs are resolved at run time through Open Targets' own search rather
# than hardcoded: the first version of this file carried EFO ids written from
# memory, and ten of the twelve did not resolve, which the benchmark reported as
# "fewer than 3 known targets" rather than as the lookup failure it was.
DISEASE_NAMES = [
    "idiopathic pulmonary fibrosis", "rheumatoid arthritis", "asthma", "obesity",
    "Crohn's disease", "inflammatory bowel disease", "Alzheimer disease",
    "type 2 diabetes mellitus", "schizophrenia", "multiple sclerosis",
    "atrial fibrillation", "psoriasis",
]

PHASES = {"PHASE_4": 4, "LAUNCHED": 4, "PHASE_3": 3, "PHASE_2_3": 3,
          "PHASE_2": 2, "PHASE_1_2": 1, "PHASE_1": 1, "EARLY_PHASE_1": 1}


def answer_sheet(efo_id: str, min_phase: int = MIN_PHASE) -> set[str]:
    """Targets of drugs for this disease that reached `min_phase` or beyond."""
    q = f'''{{ disease(efoId:"{efo_id}"){{ drugAndClinicalCandidates{{ rows{{
        maxClinicalStage drug{{ name mechanismsOfAction{{ rows{{
        targets{{ approvedSymbol }} }} }} }} }} }} }} }}'''
    data = sources.graphql(q)
    disease = data.get("disease")
    if not disease:
        return set()
    out: set[str] = set()
    for row in disease["drugAndClinicalCandidates"]["rows"]:
        if PHASES.get(row.get("maxClinicalStage") or "", 0) < min_phase:
            continue
        moa = (row["drug"].get("mechanismsOfAction") or {}).get("rows") or []
        for m in moa:
            for t in (m.get("targets") or []):
                out.add(t["approvedSymbol"])
    return out


def literature_rank(targets, disease_name):
    """Rank by PubMed hits. One request per target, so it is cached hard."""
    scored = []
    for t in targets:
        try:
            n = sources.pubmed_count(f'"{t.symbol}"[All Fields] AND "{disease_name}"[All Fields]')
        except sources.SourceError:
            n = 0
        scored.append((n, t.symbol))
    scored.sort(reverse=True)
    return [s for _, s in scored]


def evaluate_disease(efo_id: str, name: str, rng: random.Random) -> dict | None:
    truth = answer_sheet(efo_id)
    if len(truth) < 3:
        return None
    targets = agents.disease_agent(efo_id, size=SHORTLIST)
    if len(targets) < 20:
        return None

    present = {t.symbol for t in targets} & truth
    rankings = {
        "blind": [t.symbol for t in sorted(targets, key=lambda x: x.blind_score, reverse=True)],
        "published": [t.symbol for t in sorted(targets, key=lambda x: x.overall_score, reverse=True)],
        "literature": literature_rank(targets, name),
    }
    shuffled = [t.symbol for t in targets]
    rng.shuffle(shuffled)
    rankings["random"] = shuffled

    out = {"disease": name, "efo": efo_id, "n_targets": len(targets),
           "n_truth_total": len(truth), "n_truth_in_list": len(present), "arms": {}}
    for arm, order in rankings.items():
        hits = {f"top{k}": sum(1 for s in order[:k] if s in truth) for k in TOP_K}
        first = next((i + 1 for i, s in enumerate(order) if s in truth), None)
        out["arms"][arm] = {**hits, "first_rank": first}
    return out


def paired_ci(diffs, resamples=RESAMPLES, seed=SEED):
    if not diffs:
        return (0.0, 0.0, 0.0)
    rng = random.Random(seed)
    means = []
    for _ in range(resamples):
        s = [diffs[rng.randrange(len(diffs))] for _ in diffs]
        means.append(sum(s) / len(s))
    means.sort()
    lo = means[int(0.025 * resamples)]
    hi = means[int(0.975 * resamples) - 1]
    return (sum(diffs) / len(diffs), lo, hi)


def read_verdict(label, mean, lo, hi, wins, n):
    print(f"\n{label}")
    print(f"  mean difference {mean:+.3f}, 95% CI [{lo:+.3f}, {hi:+.3f}], wins {wins}/{n}")
    if lo > 0:
        print("  -> WINS. The interval excludes zero.")
    elif hi < 0:
        print("  -> LOSES. The interval excludes zero in the other direction.")
    else:
        bound = max(abs(lo), abs(hi))
        print(f"  -> A TIE, NOT A REJECTION. Zero is inside the interval; an effect up to "
              f"{bound:.3f} either way is still consistent with this result.")


def main():
    rng = random.Random(SEED)
    results = []
    print(f"AetherAI target-recovery benchmark: {len(DISEASE_NAMES)} diseases, "
          f"top {SHORTLIST} targets, drugs at phase {MIN_PHASE}+\n")
    for query in DISEASE_NAMES:
        try:
            d = agents.translate_disease(query)
            efo, name = d.efo_id, d.name
            r = evaluate_disease(efo, name, rng)
        except sources.SourceError as exc:
            print(f"  {query:34s} SKIPPED - {exc}")
            continue
        if r is None:
            print(f"  {name:34s} skipped - too few known targets or too short a list")
            continue
        results.append(r)
        b = r["arms"]["blind"]
        print(f"  {name:34s} {r['n_truth_in_list']:>3} of {r['n_truth_total']:>3} known targets "
              f"in list | blind top10 {b['top10']}, first at rank {b['first_rank']}")

    if len(results) < 5:
        print("\nToo few diseases scored to say anything. Stopping.")
        return

    print("\n" + "=" * 78)
    print(f"Mean hits in the top k, over {len(results)} diseases\n")
    print(f"{'arm':12s}" + "".join(f"{'top'+str(k):>10s}" for k in TOP_K) + f"{'median 1st':>12s}")
    for arm in ("blind", "published", "literature", "random"):
        row = f"{arm:12s}"
        for k in TOP_K:
            row += f"{st.mean(r['arms'][arm][f'top{k}'] for r in results):>10.2f}"
        firsts = [r["arms"][arm]["first_rank"] for r in results if r["arms"][arm]["first_rank"]]
        row += f"{(st.median(firsts) if firsts else float('nan')):>12.1f}"
        print(row)

    print("\n" + "=" * 78)
    for a, b, label in [
        ("blind", "random", "THE HONEST ARM vs the floor (blind - random, top 10)"),
        ("blind", "literature", "THE HONEST ARM vs popularity (blind - literature, top 10)"),
        ("published", "blind", "HOW MUCH THE LEAK IS WORTH (published - blind, top 10)"),
    ]:
        d = [r["arms"][a]["top10"] - r["arms"][b]["top10"] for r in results]
        wins = sum(1 for x in d if x > 0)
        read_verdict(label, *paired_ci(d), wins, len(d))

    Path("data").mkdir(exist_ok=True)
    Path("data/aether_benchmark.json").write_text(json.dumps(results, indent=1))
    print(f"\nPer-disease results written to data/aether_benchmark.json")


if __name__ == "__main__":
    main()
