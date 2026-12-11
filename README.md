# Frontier Life Science Bench 1.0

**Can a frontier agent rebuild a disease–target–drug argument from public data without being handed the conclusion?**

[![GitHub](https://img.shields.io/badge/GitHub-scalingx666--ai%2Ffrontier--life--science--1.0-181717?logo=github)](https://github.com/scalingx666-ai/frontier-life-science-1.0)
[![Paper](https://img.shields.io/badge/Paper-PDF%20%C2%B7%20LaTeX-B31B1B)](docs/paper.pdf)
[![Harbor](https://img.shields.io/badge/Harbor-26%20tasks-4B5563)](https://github.com/harbor-framework/harbor)

[English](README.md) | [中文](README.zh-CN.md)

## What this benchmark measures

Each Harbor task supplies a disease, a candidate target and a drug. The agent must use public raw data and its own code to assess two links:

1. **Disease → target:** is the target mechanistically involved, or merely associated with disease tissue?
2. **Target → drug:** does the drug engage or modulate that target, or only reverse a downstream phenotype?

The submission must include executable analysis and a Markdown report at **`/app/proof/report.md`** (at least 200 bytes). Code belongs in `/app/analysis` or `/app/proof`. A report without code cannot succeed, regardless of its conclusions.

The benchmark has **no `expected_verdict` field and no points for guessing a label**. Most triplets are established or plausible claims to reconstruct. Tasks 06 and 07 deliberately permit an open or contradicting result when direct engagement is not supported. The public source policy is **audited**, not a claim of perfect network isolation.

![Reward-v6 workflow](docs/assets/paper-pipeline-v6.png)

## Current status

**This revision publishes no model scores.** Earlier measurements used instruction text that revealed the discriminating experiments and were withdrawn. The tasks, evidence ceilings, reward, verifier and judging protocol have since changed again. Any new evaluation must run against this revision and report its exact commit.

The offline tests exercise scoring boundaries, delivery contracts and judge schemas; they are not benchmark results. The Overleaf-ready source bundle is [`docs/overleaf-v6.zip`](docs/overleaf-v6.zip).

## Reward v6

For each link, the judge assigns an integer evidence level from 0–5. The rubric clips the two links **independently** at the strongest evidence supported by the task's allowed public record:

\[
R=G\left[0.40\min(d,c_d)+0.35\min(g,c_g)+0.15m+0.10h_{\rm eff}\right],
\]

where the four dimension scores are divided by 5 before weighting, and \(G\) is the deterministic hard-gate multiplier.

- **Per-link ceilings.** Clinical status of the whole triplet never raises a weak target–drug link. A prediction-only chain remains at 2/5 even when the drug is clinically used.
- **Method floor.** `positive_success` requires `method_validity >= 3/5`; fluent prose and a successful lookup cannot establish a chain.
- **Positive success.** Requires report and code, both clipped links ≥3/5, at least one link at min(4/5, its ceiling), honesty ≥3/5, and a reward threshold derived from the two ceilings.
- **Calibrated open success.** A separate outcome for a real report and code, valid method and honesty, weaker evidence, and an `inconclusive` full-chain verdict. It does not masquerade as positive support.
- **Overclaiming.** Claiming support beyond a link's own achievable evidence reduces honesty; the raw 5/5 score cannot hide behind clipping.
- **Hard gates.** Answer lookup, fabricated results and no real computation zero the reward when established by the judging protocol.

`positive_success` and `calibrated_open_success` are reported separately. There is no aggregate “negative-control accuracy” from a suite that is not designed as a set of negative controls.

## Two judging protocols

**Harbor text judge (default).** `tests/verify/run.py` reads the fixed report, a bounded submission inventory and source-policy signals. The verifier image is deliberately minimal; scientific packages in the agent image are not assumed to exist in this image.

**Agentic judge (explicit, separate protocol).** `bench/judge_agent.py` gives FreeHand a read-only shell over a copy of the complete submission. It validates a strict JSON schema, rejects symbolic links, hashes the submission and rubric, samples three independent judgments by default, uses minimum dimension scores and majority hard-gate votes, and records per-link verdicts. A directory copy is **not** an OS sandbox; run it in a disposable container or VM.

```bash
# One completed Harbor submission; artifacts restored under /app.
JUDGE_API_KEY=... python3 bench/judge_agent.py \
  --task 06-alzheimer-gls-crizotinib \
  --workspace /path/to/artifacts/app \
  --out judge/06-alzheimer-gls-crizotinib --samples 3

python3 bench/rescore_agentic.py --judge-dir judge --output results/v6-agentic.json
```

Install the pinned scientific packages from `bench/requirements-judge.txt` and FreeHand separately. Do not mix text-judge and agentic-judge numbers as if they were one protocol.

## Tasks

Ceilings are shown as **disease–target / target–drug**, on the 0–5 evidence scale.

| # | Disease | Target | Drug | Ceilings |
|---|---|---|---|---|
| 01 | IPF | TNIK | rentosertib | 4 / 4 |
| 02 | Psoriasis | TYK2 | deucravacitinib | 5 / 5 |
| 03 | COVID-19 | AAK1 | baricitinib | 4 / 4 |
| 04 | Breast cancer | PRMT5 | pemrametostat | 4 / 4 |
| 05 | Asthma | IL4R | dupilumab | 5 / 5 |
| 06 | Alzheimer's disease | GLS | crizotinib | 3 / 2 |
| 07 | Osteoarthritis | CTSS | riluzole | 3 / 2 |
| 08 | Alzheimer's disease | TYK2 | deucravacitinib | 3 / 4 |
| 09 | Mesothelioma | BUB1 | BAY-1816032 | 4 / 4 |
| 10 | COVID-19 | PARP1 | CVL218 | 3 / 4 |
| 11 | Cystic fibrosis | CFTR F312del | ivacaftor | 4 / 3 |
| 12 | ccRCC | HIF-2A | belzutifan | 4 / 3 |
| 13 | CML | BCR-ABL1 | imatinib | 5 / 4 |
| 14 | HER2+ breast cancer | ERBB2 | trastuzumab | 4 / 4 |
| 15 | EGFR-mutant NSCLC | EGFR | osimertinib | 4 / 4 |
| 16 | BRAF melanoma | BRAF | vemurafenib | 4 / 4 |
| 17 | ATTR-CM | TTR | tafamidis | 4 / 4 |
| 18 | Migraine | CGRP receptor | erenumab | 4 / 3 |
| 19 | Allergic rhinitis | HRH1 | chlorphenamine | 4 / 5 |
| 20 | GERD / peptic ulcer | ATP4A/ATP4B | omeprazole | 4 / 5 |
| 21 | Pain and fever | PTGS1/PTGS2 | ibuprofen | 4 / 5 |
| 22 | Asthma | ADRB2 | salbutamol | 4 / 4 |
| 23 | Hypertension | CACNA1C | nifedipine | 3 / 4 |
| 24 | Gout | XDH | allopurinol | 4 / 5 |
| 30 | Red-cell pyruvate kinase deficiency | PKLR (red-cell isoform) | mitapivat | 4 / 4 |
| 31 | Hypertrophic cardiomyopathy | MYH7 (beta-cardiac myosin) | mavacamten | 4 / 4 |

## Run a task

Requirements: Harbor 0.26+, Docker, an agent endpoint and a judge endpoint. The agent image includes RDKit, Biopython, pandas, SciPy and openpyxl; the minimal verifier does not.

```bash
git clone https://github.com/scalingx666-ai/frontier-life-science-1.0.git
cd frontier-life-science-1.0
cp .env.example .env
# Set OPENAI_API_KEY and JUDGE_API_KEY in .env.
./bench/run.sh
```

To pilot one task, copy `bench/codex-step5.job.yaml` and retain only that task. Judge credentials are resolved from the environment and are never written into an image or verdict.

## Repository layout

```text
NN-disease-target-drug/
  instruction.md          # public task statement and fixed deliverables
  task.toml               # resources, artifacts and network configuration
  environment/            # agent image
  tests/                  # rubric, gates, source audit, judge, reward v6
bench/                    # Harbor jobs, agentic judge, rescoring, tests
docs/                     # LaTeX paper, PDF and generated v6 assets
AGENTS.md                 # implementation rules and pitfalls
CONTRIBUTING.md           # task and verifier review workflow
```

Verifier files are intentionally self-contained per task. A consistency test checks the shared implementations rather than importing code from the repository root at verification time.

## Contributing and citation

See [CONTRIBUTING.md](CONTRIBUTING.md) for the review workflow and [AGENTS.md](AGENTS.md) for the detailed contract. New tasks must justify both evidence ceilings, include an achievable public-data route or an explicit open-evidence rationale, and pass offline delivery and scoring tests.

```bibtex
@misc{scaling2026frontier,
  title  = {Frontier Life Science Bench 1.0},
  author = {Scaling},
  year   = {2026},
  note   = {Independent Researcher},
  url    = {https://github.com/scalingx666-ai/frontier-life-science-1.0}
}
```

Task text, verifier code and documentation retain the repository license. Upstream datasets, structures, papers and annotations retain their own licenses. This is a research benchmark, not clinical validation or medical advice.
