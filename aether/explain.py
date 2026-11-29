"""EXPLANATION AGENT — the English report.

Assembles, it does not interpret. There is no language model here: every
sentence is generated from a number another stage measured, so the report cannot
say anything the pipeline did not establish. That is a deliberate limit. A model
writing this section would produce better prose and would, sooner or later,
produce a confident sentence about a target nobody checked.
"""
from __future__ import annotations


def report(run) -> str:
    c, ev = run.concept, run.evidence
    L = [f"# {run.question}", "",
         f"**Understood as:** {c.name}  (`{c.disease_id}`)", ""]

    if c.warnings:
        L.append("> **Check this first.** " + c.warnings[0])
        L.append("")

    L += ["## Candidate targets", "",
          "Ranked on evidence that is *not* downstream of an existing drug. The "
          "published score folds in a clinical channel computed from drugs already "
          "in trials; ranking on it would recommend targets because somebody has "
          "already drugged them.", "",
          "| # | Target | Blind | Published | Drug evid. | Papers | Recent | Trials | Structure |",
          "|---|---|---|---|---|---|---|---|---|"]
    for i, t in enumerate(run.targets, 1):
        lit = t.literature or {}
        res = t.research or {}
        papers = "—" if lit.get("papers") is None else lit["papers"]
        recent = "—" if lit.get("papers_since_2023") is None else lit["papers_since_2023"]
        trials = "—" if res.get("trials") is None else res["trials"]
        L.append(f"| {i} | **{t.symbol}** | {t.blind_score:.3f} | {t.published_score:.3f} "
                 f"| {t.drug_channel:.3f} | {papers} | {recent} | {trials} "
                 f"| {'yes' if (t.structure or {}).get('available') else '—'} |")

    L += ["", "## Is any of this workable?", "",
          "Everything above is somebody's published assertion. This is the only "
          "stage that touches measured experimental outcomes — it pulls each "
          "target's real activity data and asks whether a model can predict "
          "potency for compounds it has never seen.", ""]
    examined = [t for t in run.targets if t.tractability is not None]
    if not examined:
        L.append("- *Not run for this query.*")
    for t in examined:
        L.append(f"- **{t.symbol}** — {t.tractability.verdict}")

    L += ["", "## How far to trust this run", ""]
    L.append(f"- **Circularity:** {int(ev.circularity * 100)}% of the published top 10 "
             f"drops out when drug-derived evidence is removed.")
    L.append(f"- **{ev.n_novel} of {len(run.targets)}** shortlisted targets have no "
             f"drug-derived evidence at all; **{ev.n_in_trials}** already appear in "
             f"human trials.")
    for n in ev.notes:
        L.append(f"- {n}")
    for f in ev.failures:
        L.append(f"- **Lookup failed:** {f}. Treated as unknown, not as zero.")

    L += ["", "## What this run did not do", ""]
    for g in run.gaps:
        L.append(f"- {g}")
    L += ["- No molecule was designed.",
          "- No structure was scored; predicted models are reported as links.",
          "- Nothing here has been tested in a laboratory.",
          "", f"*{run.seconds}s. Every figure is a lookup or a measurement.*"]
    return "\n".join(L)
