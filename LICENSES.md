# Licensing and redistribution

Every external dependency, with what it permits. **Open source code does not
imply open model weights, and neither implies commercial use.** Each row was
checked rather than assumed; where a check could not be completed that is stated
rather than guessed.

Last reviewed 2026-11-29. Anyone deploying this must re-check — terms change.

## Runtime dependencies

AetherAI's core imports nothing outside the Python standard library (PSF
licence). That is deliberate: it removes an entire class of licensing question
from the core platform.

## Data sources, all read over public HTTPS

| Source | Used for | Licence | Commercial use | Attribution |
|---|---|---|---|---|
| **Open Targets Platform** | disease resolution, target associations, clinical candidates | CC0 1.0 (data) | permitted | requested, not required |
| **Europe PMC** | literature records, abstracts, DOIs | varies per record; metadata open, abstracts per publisher | metadata yes; **full text varies per article** | per publisher |
| **PubMed / NCBI E-utilities** | hit counts, PMIDs | US public domain | permitted | NCBI asks for a tool/email identifier |
| **ClinicalTrials.gov** | registered studies | US public domain | permitted | requested |
| **Ensembl** | gene records, loci, biotypes | Apache 2.0 (code), data free to use | permitted | requested |
| **UniProt** | curated protein function, domains, localisation | CC BY 4.0 | permitted **with attribution** | **required** |
| **ChEMBL** | measured bioactivity | CC BY-SA 3.0 | permitted; **share-alike applies to derived data** | **required** |
| **AlphaFold DB** | predicted structures | CC BY 4.0 | permitted **with attribution** | **required** |

**Correction, 2026-11-30.** This table previously recorded Boltz-2, Chai-1 and
Protenix as "licence not verified". They were checked against each repository's
own LICENSE file and README, and all three are **more permissive than assumed** —
MIT, Apache 2.0 and Apache 2.0 respectively, each explicitly covering model
weights as well as code. Recording "unverified" when the answer was available in
one request is the same failure as guessing, in the opposite direction: it made
three usable models look blocked.

Two of these carry real obligations rather than courtesies: **ChEMBL's
share-alike** propagates to anything derived from its data, and **UniProt,
AlphaFold DB and ChEMBL all require attribution**. A product built on this
platform inherits both.

## Rate limits observed in code

| Source | Limit | Where enforced |
|---|---|---|
| NCBI E-utilities | 3 requests/second unauthenticated | `sources._throttle`, not left to callers |
| Others | no published hard limit; responses cached under `data/` | `sources._get` |

## Components evaluated and NOT integrated

| Component | Repository | Finding | Decision |
|---|---|---|---|
| **CRISPR-GPT** | [cong-lab/crispr-gpt-pub](https://github.com/cong-lab/crispr-gpt-pub) | Code is public — 17 modules. **No LICENSE file**, which means all rights reserved by default. The authors state the full system is withheld for safety reasons pending AI regulation; what is public is a "light version". Needs an OpenAI key. | **Not bundled, not redistributed.** Optional local adapter: the researcher clones it themselves and sets `AETHER_CRISPR_GPT_DIR`. See `aether/gated.py`. |
| **AlphaFold 3** | DeepMind | Weights granted per non-commercial applicant by application; **not downloadable**. The licence restricts output as well as weights. | Adapter present, gated on `AF3_WEIGHTS_DIR`. AlphaFold DB (AF2 lineage, CC BY 4.0) used instead. |
| **Boltz-2** | [jwohlwend/boltz](https://github.com/jwohlwend/boltz) | **Verified 2026-11-30: MIT for code AND weights**, explicitly permitting academic and commercial use. Separately: Boe *et al.*, *Digital Discovery* 2026, **5**, 5001 report its affinity predictions are insensitive to pose quality and to mutation of key pocket residues. | **Not integrated — and licensing is not why.** The blockers are GPU compute and the fact that its affinity output has not passed a known-answer test here. |
| **Chai-1** | [chaidiscovery/chai-lab](https://github.com/chaidiscovery/chai-lab) | **Verified 2026-11-30: Apache 2.0 covering code and model weights**, academic and commercial use permitted. | **Not integrated.** Blocker is compute and validation, not licence. |
| **Protenix** | [bytedance/Protenix](https://github.com/bytedance/Protenix) | **Verified 2026-11-30: Apache 2.0 including model parameters.** | **Not integrated.** Blocker is compute and validation, not licence. |
| **ESMFold** | [facebookresearch/esm](https://github.com/facebookresearch/esm) | Not yet evaluated. | Not integrated. |

## Optional components

| Component | Licence position |
|---|---|
| **Hara Vara** (`dmta`) — chemistry examiner | Sister project by the same author. Not vendored; located at runtime. Brings RDKit (BSD-3), scikit-learn (BSD-3), NumPy (BSD-3). |
| **3Dmol.js** — in-browser structure viewer | BSD-3-Clause, loaded from CDN. |
| **React, MUI, Babel standalone** | MIT, loaded from CDN. |

## Standing rules for this repository

1. No third-party code is vendored without a licence that permits redistribution.
2. A repository with **no licence file** is treated as all-rights-reserved.
3. Model weights are assessed separately from the code that runs them.
4. An adapter that detects a locally installed tool is not redistribution; bundling it is.
5. Nothing in this repository sends user data to an external model provider. No
   API keys are required by the core, and none are stored in it.
