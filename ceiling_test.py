#!/usr/bin/env python3
"""Can this pipeline, in principle, find a genuinely novel target?

THE TEST
--------
Take drug programmes where an AI platform identified a target that was NOT the
obvious one, and the programme then reached the clinic. Ask a simpler question
than "does AetherAI rank it highly":

    Would a shortlist a human would actually read have contained it?

"Present in the database" is the wrong bar, and getting that wrong is recorded
here because it nearly shipped. The first version of this test looked 500 deep,
found nothing, and was about to report that TNIK is absent from Open Targets for
IPF entirely. Looking 2,000 deep found it at rank 966 of 2,776. Absent and
present-but-unreachable are different claims, and only the second one is true.

So the bar is the shortlist: nobody reads 966 targets. A pipeline that ranks the
answer below two-thirds of the genome has not found it, even though the row
exists.

WHY THIS TEST EXISTS
--------------------
Every other number in this repository measures how well we re-rank associations
that Open Targets already has. That is a real question and this is a different
one. A target-discovery pipeline that can only rediscover published associations
should say so in those words, because the people who would use it are trying to
find things that are not yet published.

Run:  python3 ceiling_test.py
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

from aether import agents, sources

# Each case: (target symbol, ensembl id, disease query, what happened, source)
# Chosen because the programme is public, reached the clinic, and the target was
# identified by computational analysis rather than taken from existing literature.
CASES = [
    ("TNIK", "ENSG00000154310", "idiopathic pulmonary fibrosis",
     "Identified by Insilico's PandaOmics; inhibitor INS018_055 (rentosertib) "
     "reached Phase IIa with results in Nature Medicine, June 2025."),
]

DEEP = 3000          # deep enough that "absent" means absent, not unpaged
# Shortlist sizes a human might plausibly act on. A target below the largest of
# these was not found, whatever its row number says.
ACTIONABLE = (10, 50, 200)


def check(symbol: str, ensembl: str, query: str, note: str) -> dict:
    print(f"\n{'=' * 74}\n{symbol} for {query}\n  {note}\n")

    disease = agents.translate_disease(query)
    print(f"  disease resolved to {disease.efo_id} ({disease.name})")

    q = (f'{{ disease(efoId:"{disease.efo_id}"){{ associatedTargets'
         f'(page:{{index:0,size:1}}){{ count }} }} }}')
    total = sources.graphql(q)["disease"]["associatedTargets"]["count"]
    print(f"  Open Targets associates {total} targets with it")

    depth = min(DEEP, total)
    rows = agents.disease_agent(disease.efo_id, size=depth)
    rank = next((i for i, t in enumerate(sorted(rows, key=lambda x: x.blind_score,
                                                reverse=True), 1)
                 if t.symbol == symbol), None)

    # Ask from the target's side too, so "absent" cannot be an artefact of paging.
    q2 = (f'{{ target(ensemblId:"{ensembl}"){{ approvedSymbol associatedDiseases'
          f'(page:{{index:0,size:500}}){{ count rows{{ score disease{{ id }} }} }} }} }}')
    t = sources.graphql(q2)["target"]
    linked = {r["disease"]["id"]: r["score"] for r in t["associatedDiseases"]["rows"]}
    from_target_side = linked.get(disease.efo_id)
    print(f"  {symbol} has {t['associatedDiseases']['count']} disease associations; "
          f"this disease is {'among them' if from_target_side else 'NOT among them'}")

    if rank is None:
        print(f"\n  -> ABSENT from {depth} checked of {total}.")
        actionable = False
    else:
        pct = 100.0 * rank / total
        print(f"\n  -> present at blind rank {rank} of {total} (bottom {100-pct:.0f}% "
              f"is below it; it sits at the {pct:.0f}th percentile).")
        hit = [k for k in ACTIONABLE if rank <= k]
        actionable = bool(hit)
        if actionable:
            print(f"     Within a top-{min(hit)} shortlist: a human would have seen it.")
        else:
            print(f"     NOT within a top-{max(ACTIONABLE)} shortlist. The row exists; "
                  f"nobody would have read that far.")
    return {"symbol": symbol, "disease": disease.name, "total_targets": total,
            "checked": depth, "rank": rank, "actionable": actionable}


def main():
    print(__doc__.split("Run:")[0].strip())
    results = [check(*c) for c in CASES]

    print(f"\n{'=' * 74}\nVERDICT\n")
    hits = [r for r in results if r["actionable"]]
    print(f"  {len(hits)} of {len(results)} would have appeared in a shortlist "
          f"a human would read (top {max(ACTIONABLE)}).\n")
    if len(hits) < len(results):
        for r in results:
            if not r["actionable"]:
                where = f"rank {r['rank']} of {r['total_targets']}" if r["rank"] else "absent"
                print(f"  {r['symbol']} / {r['disease']}: {where}")
        print()
        print("  This is a CEILING on the architecture, not a scoring bug. Open Targets")
        print("  aggregates published evidence, and a target is novel precisely because")
        print("  that evidence does not exist yet. The association can be in the database")
        print("  and still sit below two-thirds of the genome, because what put it there")
        print("  was weak and indirect at the time.")
        print()
        print("  So: AetherAI can triage and examine associations the literature already")
        print("  supports. It cannot discover the kind of target that makes these")
        print("  platforms famous, and no amount of agent orchestration over this source")
        print("  will change that. The honest framing of the product follows from this.")
        print()
        print("  What would change it: the primary data those platforms analyse --")
        print("  tissue-level expression, proteomics, perturbation screens -- rather than")
        print("  a database of conclusions other people have already published.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
