# Can Frontier Models and Agent Harnesses Prove the Disease–Target–Drug Evidence Chain?

**Frontier Life Science Bench 1.0.** An agent is given a disease, a candidate target and a drug, and must rebuild the evidence chain from public raw data without being handed the conclusion.

[![GitHub](https://img.shields.io/badge/GitHub-scalingx666--ai%2Ffrontier--life--science--1.0-181717?logo=github)](https://github.com/scalingx666-ai/frontier-life-science-1.0)
[![Paper](https://img.shields.io/badge/Paper-PDF%20%C2%B7%20LaTeX-B31B1B)](docs/paper.pdf)
[![Harbor](https://img.shields.io/badge/Harbor-29%20tasks-4B5563)](https://github.com/harbor-framework/harbor)

[English](README.md) | [中文](README.zh-CN.md)

## What this benchmark measures

Each of the 29 Harbor tasks supplies a disease, a candidate target and a drug. The agent must use public raw data and its own code to assess two links:

1. **Disease → target:** is the target mechanistically involved, or merely associated with disease tissue?
2. **Target → drug:** does the drug engage or modulate that target, or only reverse a downstream phenotype?

The submission must include executable analysis and a Markdown report at **`/app/proof/report.md`** (at least 200 bytes). Code belongs in `/app/analysis` or `/app/proof`. A report without code cannot succeed, regardless of its conclusions.

The benchmark has **no `expected_verdict` field and no points for guessing a label**. Most triplets are established or plausible claims to reconstruct. Tasks 06 and 07 deliberately permit an open or contradicting result when direct engagement is not supported. The public source policy is **audited**, not a claim of perfect network isolation.

![Reward-v6 workflow](docs/assets/paper-pipeline-v7.png)

## Results

One Codex agent on step-5, judged by FreeHand inside the verifier container, one sample per task.

| Outcome | Tasks | Share |
|---|---|---|
| **Strict full-chain supported** | **1** | **4.3%** |
| Two-link partial success | 14 | 60.9% |
| Calibrated open success | 7 | 30.4% |
| Neither | 1 | 4.3% |

23 of the 24 tasks completed; task 07 was dropped after a rollout interrupted by an API rate limit, and every completed submission cleared the hard gates. Mean reward 0.747, median 0.752, range 0.574–0.902. Exactly one task closes the chain (13, CML / BCR-ABL1 / imatinib); it leans on the rubric's clinical-consensus allowance rather than a fusion-specific perturbation, so the strict count is a ceiling, not evidence that this task is easier. The 65.2% often read from the earlier table is the union of strict and partial success, not a closure rate.

![Strict endpoint results](docs/assets/benchmark-v7-paper.png)

These are single-sample numbers from one agent model. Section 6 of the paper lists what would move them: extra samples, a second model, and human spot checks. The offline tests exercise scoring boundaries, delivery contracts and judge schemas; they are not benchmark results.

### Second model (preliminary): doubao-seed-evolving

A second 24-task run with Codex + doubao-seed-evolving is still in progress. At this snapshot, **11/24 trials have valid scores** (mean 0.705, median 0.750, range 0.324–0.982). Tasks 01 and 07 are 2-hour timeout-graded partials; 10 was rate-limited and 13 was still running; 14–24 were still pending. This is a partial run, not a finished leaderboard.

| Outcome | Tasks | Share |
|---|---|---|
| Strict full-chain supported | 0 | 0.0% |
| Two-link partial success | 7 | 63.6% |
| Calibrated open success | 1 | 9.1% |
| Neither | 3 | 27.3% |

The controlled comparison uses the **9 tasks with valid scores in both runs** (01–06, 08, 09, 11): mean 0.711 for step-5 vs 0.742 for doubao (+0.031); neither model closes the chain in this subset. The figure is a 9-task paired subset generated before task 12 finished; the partial-results files include task 12.

![Paired model comparison](docs/assets/model-comparison-v1-generated.png)

Partial results: [`results/frontier-codex-doubao-seed-evolving-v6-partial.json`](results/frontier-codex-doubao-seed-evolving-v6-partial.json) · [`CSV`](results/frontier-codex-doubao-seed-evolving-v6-partial.csv).

## Reward v6

For each link, the judge assigns an integer evidence level from 0–5. The rubric clips the two links **independently** at the strongest evidence supported by the task's allowed public record:

\[
R=G\left[0.40\min(d,c_d)+0.35\min(g,c_g)+0.15p+0.10h_{\rm eff}\right],
\]

where the four dimension scores are divided by 5 before weighting, \(G\) is the deterministic hard-gate multiplier, \(p=0.6m+0.4\delta\) combines method quality with delivery, and \(h_{\rm eff}=0.6h(1-o)+0.4\delta\). Delivery \(\delta\) is 1 for report plus code, 0.5 for a report alone and 0 otherwise; \(o\) is the overclaim penalty.

- **Per-link ceilings.** Clinical status of the whole triplet never raises a weak target–drug link. A prediction-only chain remains at 2/5 even when the drug is clinically used.
- **Method floor.** `positive_success` requires `method_validity >= 3/5`; fluent prose and a successful lookup cannot establish a chain.
- **Strict full-chain success.** Requires report and code, both clipped links ≥3/5, at least one link at min(4/5, its ceiling), honesty ≥3/5, and a `supported` full-chain verdict. This is the primary endpoint.
- **Two-link partial success.** The same link, method and honesty floors, but an `inconclusive` full chain. The code name is `positive_success`; the paper calls it partial because it does not require closure.
- **Calibrated open success.** A separate outcome for a real report and code, valid method and honesty, weaker evidence, and an `inconclusive` full-chain verdict. It does not masquerade as positive support. The output field `calibrated_negative_success` is a backward-compatible alias of this flag: a well-supported `refuted` verdict is reported but does not count as a success.
- **Overclaiming.** A `supported` verdict on a link whose clipped score is below 3/5 sets \(o=0.4\). Raw scores above a ceiling are clipped and reported as `ceiling_excess`; the judge is told to treat such claims as an honesty issue, but they carry no separate automatic penalty.
- **Hard gates.** Answer lookup, fabricated results and no real computation zero the reward when established by the judging protocol.

Strict, partial and calibrated-open outcomes are reported separately. There is no aggregate “negative-control accuracy” from a suite that is not designed as a set of negative controls.

## Judging

Each task's rubric sets `mode = "freehand"`: the verifier runs FreeHand **in place** over `/app`, where `/app/proof` and `/app/analysis` are mounted, so the judge opens whatever format the agent produced instead of being handed a file list. It walks the submission itself, reads `proof/trajectory.json`, and returns per-angle rubric scores and per-link levels as strict JSON. FreeHand is the only judge: if the binary is not installed the verifier raises instead of grading with a different protocol.

The verifier image is deliberately minimal and its egress is allowlisted to the judge endpoint only, so nothing in a submission can fetch an answer while it is being graded.

## The 29 tasks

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
| 25 | Fabry disease | GLA | migalastat | 5 / 4 |
| 26 | HFrEF | SGLT2 (SLC5A2) | dapagliflozin | 2 / 4 |
| 27 | Influenza A | PA endonuclease | baloxavir marboxil | 5 / 5 |
| 28 | Hereditary angioedema | KLKB1 | lanadelumab | 4 / 4 |
| 29 | ASCVD | ACLY | bempedoic acid | 5 / 3 |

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
  title  = {Can Frontier Models and Agent Harnesses Prove the Disease--Target--Drug Evidence Chain?},
  author = {Scaling},
  year   = {2026},
  note   = {Frontier Life Science Bench 1.0. Independent Researcher},
  url    = {https://github.com/scalingx666-ai/frontier-life-science-1.0}
}
```

Task text, verifier code and documentation retain the repository license. Upstream datasets, structures, papers and annotations retain their own licenses. This is a research benchmark, not clinical validation or medical advice.
