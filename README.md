<div align="center">

# AetherAI

**Ask about any disease in plain English. Get an evidence-ranked target
shortlist, with every number traceable and every gap stated.**

An open research platform for target discovery. Non-commercial.

`conversational interface` · `biology translator` · `multi-agent evidence` ·
`structure` · `chemistry examiner` · `plain-English report`

</div>

---

## The platform

```
                         ┌─────────────────────────────┐
     any disease  ──────▶│  CONVERSATIONAL INTERFACE   │   web UI or CLI
     in plain English    └──────────────┬──────────────┘
                                        ▼
                         ┌─────────────────────────────┐
                         │     BIOLOGY TRANSLATOR      │   phrase → a concept
                         │   disease understanding     │   the evidence indexes
                         └──────────────┬──────────────┘
                                        ▼
                         ┌─────────────────────────────┐
                         │     ORCHESTRATOR AGENT      │
                         └──────────────┬──────────────┘
                   ┌────────────────────┼────────────────────┐
                   ▼                    ▼                    ▼
            ┌─────────────┐     ┌─────────────┐     ┌─────────────┐
            │ LITERATURE  │     │   DISEASE   │     │  RESEARCH   │
            │    AGENT    │     │    AGENT    │     │    AGENT    │
            │  what was   │     │ what links  │     │ what is in  │
            │  published  │     │ to disease  │     │trials now   │
            └──────┬──────┘     └──────┬──────┘     └──────┬──────┘
                   └────────────────────┼────────────────────┘
                                        ▼
                         ┌─────────────────────────────┐
                         │     BIOLOGICAL TARGETS      │
                         └──────────────┬──────────────┘
                            ┌───────────┴───────────┐
                            ▼                       ▼
                   ┌─────────────────┐    ┌──────────────────┐
                   │   CRISPR-GPT    │    │   STRUCTURE AI   │
                   │  validation     │    │  AlphaFold DB /  │
                   │  protocol       │    │  AlphaFold 3     │
                   └────────┬────────┘    └─────────┬────────┘
                            └───────────┬───────────┘
                                        ▼
                         ┌─────────────────────────────┐
                         │   DRUG DISCOVERY AGENT      │   is this target
                         │   chemistry examiner        │   workable at all?
                         └──────────────┬──────────────┘
                                        ▼
                         ┌─────────────────────────────┐
                         │   EVIDENCE & VALIDATION     │   how circular is
                         │                             │   this ranking?
                         └──────────────┬──────────────┘
                                        ▼
                         ┌─────────────────────────────┐
                         │     EXPLANATION AGENT       │
                         └──────────────┬──────────────┘
                                        ▼
                              PLAIN-ENGLISH REPORT
```

## Quick start

No API keys. No accounts. No build step. Python 3.10+.

```bash
git clone https://github.com/mkchoithani/AETHER-AI.git && cd AETHER-AI
python3 -m aether.server          # then open http://127.0.0.1:8900
```

Or from the terminal:

```bash
python3 -m aether.interface "what should we target in ulcerative colitis?"
```

The core runs on the **Python standard library alone**. That is a design
constraint, not an accident: a research tool a lab cannot install is not a
research tool.

## It takes the question however you ask it

The translator handles the phrasings researchers actually type, and tells you
when it had to make a choice on your behalf:

| You type | It resolves |
|---|---|
| `psoriasis` | psoriasis |
| `what should we target in ulcerative colitis?` | ulcerative colitis |
| `find a new treatment for amyotrophic lateral sclerosis` | amyotrophic lateral sclerosis |
| `design a drug for type 2 diabetes` | type 2 diabetes mellitus |
| `fibrosis` | ⚠ *flagged — a process, not one disease* |

A vague query is not silently narrowed. `fibrosis` matches a dozen conditions,
and picking one is a clinical judgement, not a string match — so the platform
resolves it, says so, and lists what else it matched.

## What makes the ranking different

**Evidence that exists only because a drug exists is excluded from the ranking.**

Most disease–target evidence scores fold in a clinical channel computed from
drugs already in trials. Rank on that and you recommend targets *because
somebody already drugged them* — which is useful for a competitor analysis and
useless for discovery.

AetherAI computes a **blind score** with those channels removed, keeps the
published score alongside, and then reports how far apart the two rankings are:

> **Circularity: 40%** — four of the published top ten drop out once
> drug-derived evidence is removed.

That number is the headline of every run. It tells a researcher how much of the
apparent consensus on a disease is just a record of what has already been tried.

## The six stages, and what each is worth

| Stage | Does | Honest limit |
|---|---|---|
| **Biology translator** | plain English → an indexed disease concept | takes the top match; warns when the phrase is broad or the match is distant |
| **Disease agent** | ranked targets, blind and published | inherits whatever bias is in the underlying aggregation |
| **Literature agent** | papers on the pair, and how recent | measures attention, not truth. Never folded into a score |
| **Research agent** | registered human trials | free-text match on the target name: a floor on activity, not a census |
| **Structure** | predicted model, with a link | **reported, never scored** — see below |
| **Chemistry examiner** | can a model predict potency for compounds it has never seen? | the only stage touching measured experimental outcomes. ~1 min per target, so it runs on demand |

### The chemistry examiner

Open any target in the interface and press **Run the chemistry examiner**. It downloads
every measured potency value for that target and fits the same model three ways:

| Split | What it tests | TYK2 |
|---|---|---|
| random | compounds resembling the training set | ρ 0.75 |
| scaffold | chemotypes never seen before | ρ 0.63 |
| **time** | **compounds made later — what production faces** | **ρ 0.18** |

The gap between the first row and the last is the point. A model for TYK2 looks strong
until you ask it to rank compounds made after the ones it learned from, where it drops to
near chance. Every other figure in the platform is somebody's published claim; this one is
a measurement, and it is usually the least flattering number on the page.

### Why structures are reported and not scored

The obvious thing to do with a predicted structure is dock compounds into it and
score the fit. We do not, because that step was put through a known-answer test
in the sister project and **failed four times on experimentally measured
structures** — the best possible input. A predicted structure is a guess at that
same input, so scoring with it would buy a better input to a function that does
not work. The day a structure-based score passes a known-answer test, this
section changes and says so.

## Validation

Every claim this platform makes is tested against an answer that was known in
advance. Two suites ship with it.

**`validation_test.py` — can the ranking recover targets that became drugs?**
For each disease, the targets of drugs that reached Phase 3 are the answer
sheet. Four arms compete: the blind score, the published score (which is allowed
to see the answer), ranking by paper count, and a random floor. Paired bootstrap
intervals, resampled over **diseases** rather than targets, because diseases are
the independent unit.

**`ceiling_test.py` — can this architecture find something genuinely new?**
Takes targets that were identified computationally and went on to the clinic, and
asks whether a shortlist a human would actually read would have contained them.
The answer so far is sobering and is reported as such:

> A published-evidence aggregator can only rank associations somebody has
> already published. A genuinely novel target is novel *precisely because* that
> evidence does not exist yet — so it can be in the database and still sit below
> two thirds of the genome. **AetherAI triages and examines known associations.
> It does not discover targets from nothing**, and no amount of agent
> orchestration over this kind of source will change that.

Closing that gap needs primary data — tissue-level expression, proteomics,
perturbation screens — not another agent. That is the roadmap.

## Errors this project found in itself

Kept here deliberately. A platform that reports no mistakes is not being checked.

- **The blind score was wrongly described.** It was documented as the provider's
  own formula over a subset of channels. Measured across 36 targets where the two
  must agree exactly, it matched **zero times**, averaging 0.151 high. It is now
  declared as our own aggregation, and the two scores are never subtracted.
- **A valid ID is not a resolvable one.** An early version resolved diseases
  through a general ontology service, which returns correct terms the evidence
  layer does not index. Ten of twelve benchmark diseases silently came back empty
  — including rheumatoid arthritis, which has dozens of approved drugs.
- **A missing field is not a zero.** A literature lookup returning no count was
  briefly read as "no papers". A failed lookup and a real zero now render
  differently everywhere.

## Optional components

| Component | Status | How to enable |
|---|---|---|
| **Chemistry examiner** | optional | clone [Hara Vara](https://github.com/mkchoithani/DrugDiscoveryPlatform) beside this repo and it is found automatically, or set `AETHER_HARAVARA_DIR`. Reported as unavailable if missing, never skipped silently |
| **CRISPR-GPT** | not bundled | code is public at [cong-lab/crispr-gpt-pub](https://github.com/cong-lab/crispr-gpt-pub), but **carries no licence**, so it is not ours to redistribute. Clone it yourself, set `AETHER_CRISPR_GPT_DIR` and `OPENAI_API_KEY` |
| **AlphaFold 3** | not available | weights are granted per non-commercial applicant and cannot be downloaded. Set `AF3_WEIGHTS_DIR` once granted. AlphaFold DB (AlphaFold 2) is wired in already |

Note on CRISPR-GPT: its authors withhold the full system for stated safety
reasons pending AI regulation. What is public is a light version. Even working,
it produces a *protocol*, not a result — it still needs a bench.

## Data sources

| Source | Used for | Licence |
|---|---|---|
| [Open Targets](https://platform.opentargets.org/) | disease resolution, target associations, clinical candidates | CC0 |
| [PubMed](https://pubmed.ncbi.nlm.nih.gov/) | literature volume and recency | public domain |
| [ClinicalTrials.gov](https://clinicaltrials.gov/) | registered human studies | public domain |
| [ChEMBL](https://www.ebi.ac.uk/chembl/) | measured bioactivity | CC BY-SA 3.0 |
| [AlphaFold DB](https://alphafold.ebi.ac.uk/) | predicted structures | CC BY 4.0 |

Responses are cached under `data/` (gitignored). PubMed is rate-limited to
NCBI's published 3 requests/second — the limiter is in the source layer, not left
to callers to remember.

## Layout

```
aether/
  interface.py     conversational front end (CLI)
  server.py        HTTP server for the web UI — standard library only
  translator.py    BIOLOGY TRANSLATOR
  orchestrator.py  ORCHESTRATOR AGENT
  agents.py        LITERATURE · DISEASE · RESEARCH agents
  structure.py     STRUCTURE AI
  discovery.py     DRUG DISCOVERY AGENT (chemistry examiner)
  validation.py    EVIDENCE & VALIDATION
  explain.py       EXPLANATION AGENT
  gated.py         components this install cannot run, and why
  sources.py       every network call in the platform, in one file
ui/index.html      Material UI single-page app, no build step
validation_test.py known-answer benchmark
ceiling_test.py    can this find something genuinely new?
```

## Status and intended use

Research prototype, actively developed. Not validated for clinical, diagnostic
or therapeutic use. No output should inform a decision about a patient.

Contributions welcome, particularly: primary-data agents that would lift the
ceiling described above, additional validation cases, and any result that
contradicts one of ours.
