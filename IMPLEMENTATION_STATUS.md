# Implementation status

Honest state of every component in the target architecture. **Nothing is marked
built unless it has been run.** Updated 2026-11-29, branch
`phase-1-scientific-foundation`.

## A. Current architecture assessment

Before this branch, AetherAI was 1,143 lines across 11 modules: a working
disease→target pipeline over four public sources, with a Material UI front end
and two known-answer test suites. Its real strengths were the *blind score*
(ranking with drug-derived evidence removed, and reporting the resulting
circularity) and a discipline of naming what each stage could not do.

Its real weaknesses, measured not guessed:

- **No gene or protein layer at all.** The platform ranked targets without ever
  saying what a target *is*.
- **Literature was a hit count.** A number cannot be cited or contradicted.
- **No shared evidence schema.** Each agent returned its own dict shape, so the
  difference between "found nothing" and "could not look" lived in whichever key
  that agent happened to use.
- **No licensing record.**
- **RDKit, MCP, knowledge graph, chemistry agents: absent.**

## B. Gap analysis against the target architecture

| Agent in brief | Status | Note |
|---|---|---|
| A. Biology Translator | **built** | handles conversational phrasings; flags over-broad terms |
| B. Literature Research | **built this branch** | Europe PMC: titles, DOIs, years, designs, contradiction flags |
| C. Disease Intelligence | **built** | Open Targets, blind + published scoring |
| D. Gene Intelligence | **built this branch** | Ensembl + UniProt, curated only |
| E. CRISPR Knowledge | **built** | independent, literature-backed, research-level only — no protocols, no guide design |
| F. Structure Intelligence | **built** | model adapter interface; 6 backends registered (AlphaFold DB live, AF3/Boltz-2/Chai-1/Protenix/ESMFold declaring blockers); emits Evidence graded PREDICTED |
| G. Molecular Intelligence | **built & wired** | RDKit computed descriptors + PubChem lookup, kept apart; Tanimoto similarity; Lipinski counted never enforced |
| H. Generative Chemistry | **framework built** | adapter interface (REINVENT 4, SAFE-GPT, f-RAG declaring blockers) + a BRICS recombination baseline graded HYPOTHESIS |
| I. ADMET Intelligence | **built** | PAINS/BRENK/NIH/ZINC alerts, oral-range context, QED; no predicted toxicity, carries this platform's own logD/solubility result |
| J. Retrosynthesis | **built** | SA score, disconnection count, purchasability, citations; emits no protocols |
| K. Clinical Intelligence | **partial** | ClinicalTrials.gov wired as the research agent |
| L. Evidence & Validation | **built this branch** | shared schema with graded claims |
| M. Explanation | **built** | deterministic; no language model in the report path |
| Orchestrator | **built** | intent routing, agent registry, dependency resolution, concurrency waves, per-job failure isolation, execution trace. No retries yet |
| Knowledge graph | **built** | in-memory, provenance-enforced, identifier-merged; refuses ungraded edges |

## C. What this branch adds

| File | Lines | Does |
|---|---|---|
| `aether/evidence.py` | 130 | Graded evidence record: `MEASURED / PUBLISHED / AGGREGATED / PREDICTED / HYPOTHESIS`, status `OK / EMPTY / FAILED / SKIPPED / UNAVAILABLE`, sources, contradictions, uncertainty, provenance |
| `aether/gene.py` | 190 | Gene Intelligence Agent: Ensembl locus + UniProt curated function, domains, localisation |
| `aether/literature.py` | 130 | Literature Agent: citable records, study-design inference, negative-result flagging |
| `aether/planner.py` | 215 | Intent classifier, agent registry, dependency resolution, concurrency waves |
| `aether/crispr.py` | 175 | CRISPR Knowledge Agent: published perturbation work, modality inference, negative-result flagging |
| `tests/test_phase1.py` + `tests/test_planner.py` | 300 | 33 tests, 30 offline |
| `LICENSES.md` | 67 | Per-dependency licensing audit |

Modified: `sources.py` (Ensembl, UniProt, Europe PMC), `orchestrator.py` (new
stages + evidence trail), `agents.py` (two slots on `Target`).

## D. Design decisions worth challenging

**The evidence grade is the core of the design.** A platform that averages a
measured IC50, a GWAS hit and a model's guess into one confidence number has
destroyed the only information a scientist needs. Grades are kept separate and
`trustworthy_as_fact` is true only for experimental ones.

**A failed lookup may not keep a value.** `Evidence.fail()` clears it. A
half-filled value behind a failed status renders as a finding, which is the most
dangerous bug this platform could have. Pinned by test.

**No language model writes any scientific sentence.** The explanation agent
assembles from measured values. A model here would produce better prose and,
eventually, a confident sentence about a target nobody checked.

## E. Bug found and fixed in this branch

`tractability_note` reported **CARD14 as a precedented kinase target**. CARD14 is
a MAGUK scaffold whose guanylate-kinase-like domain is catalytically dead — the
substring "kinase" appears in a *fold* name. A wrong druggability claim attached
to a real gene is worse than silence, because it is specific and confident. Fixed
with an explicit pseudokinase exclusion list and pinned by two tests.

## F. Phase 1 remaining

1. ~~Europe PMC full text~~ — **done**, open-access records only, conclusions quoted verbatim.
2. ~~Structure agent provenance~~ — **done**, graded PREDICTED.
3. ~~Retries and backoff~~ — **done**, selective: 408/429/5xx retried, 404/400 not.
4. ~~Molecular agent not wired in~~ — **done**. `chemistry.py` gives it real
   compounds: Open Targets knows which drugs hit each target, so the molecular
   agent characterises them. A `chemistry` intent routes to it, and it also runs
   for discovery and overview questions.
5. ~~Backend matrix / H / I / J / knowledge graph~~ — **all built and wired**.
   The plan panel now shows the knowledge graph and every registered model with
   its availability and weights licence; ADMET and synthesis feasibility appear
   on each characterised compound.

### Known performance limit

A cold run on an unseen disease with ten targets takes about **85 seconds**; a
cached one takes about five. The cost is network, not compute: ten targets
across Open Targets, Europe PMC, PubMed, ClinicalTrials.gov, Ensembl, UniProt,
AlphaFold DB and PubChem, with NCBI throttled to 3 requests a second. Two bounds
were added after measuring 166s: full text is fetched only for the deep targets,
and compound enrichment is capped at the two most advanced compounds per target.
4. ~~UI surfacing of the plan, evidence grades and execution trace~~ — **done**.
   The interface now draws the research plan (intent, execution waves, what was
   skipped and why, per-agent timing), the evidence trail as a graded bar, and
   the gene, literature and perturbation records inside each target.

## How to run

```bash
python3 -m aether.server            # UI at http://127.0.0.1:8900
python3 -m aether.interface "psoriasis"
python3 -m pytest tests/ -q         # 11 offline
AETHER_LIVE=1 python3 -m pytest tests/ -q   # 14 with network
```

## Known limitations

- Study design is inferred from title/abstract text — indicative only.
- Only top-cited records are inspected; not a systematic review.
- The ceiling finding stands: a published-evidence aggregator re-ranks what is
  already published and cannot discover a novel target.
