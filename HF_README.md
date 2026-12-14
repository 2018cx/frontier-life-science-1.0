---
license: other
license_name: research-use-see-provenance
pretty_name: Frontier Life Science Bench 1.0
language:
- en
size_categories:
- n<1K
task_categories:
- other
tags:
- harbor
- agent-benchmark
- life-sciences
- bioinformatics
- drug-discovery
- scientific-reasoning
- reward-design
---

# Can Frontier Models and Agent Harnesses Prove the Disease–Target–Drug Evidence Chain?

**Frontier Life Science Bench 1.0.** An agent is given a disease, a candidate target and a drug, and must rebuild the evidence chain from public raw data without being handed the conclusion.

[GitHub](https://github.com/scalingx666-ai/frontier-life-science-1.0) · [Paper PDF](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.pdf) · [LaTeX](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.tex)

This dataset contains **24 self-contained Harbor tasks**. Each gives a disease, a candidate target and a drug, and asks the agent to assess the disease–target and target–drug links from public raw data and executable analysis. There is no expected-verdict label and no reward for guessing one. Tasks 06 and 07 explicitly allow an open or contradicting result when direct engagement is unsupported.

![Reward-v6 workflow](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/paper-pipeline-v7.png)

## Results

One Codex agent on step-5, judged by FreeHand inside the verifier container, one sample per task.

| Outcome | Tasks | Share |
|---|---|---|
| **Strict full-chain supported** | **1** | **4.3%** |
| Two-link partial success | 14 | 60.9% |
| Calibrated open success | 7 | 30.4% |
| Neither | 1 | 4.3% |

23 of the 24 tasks completed; task 07 was dropped after a rollout interrupted by an API rate limit, and every completed submission cleared the hard gates. Mean reward 0.747, median 0.752, range 0.574–0.902. Exactly one task closes the chain (13, CML / BCR-ABL1 / imatinib); it leans on the rubric's clinical-consensus allowance rather than a fusion-specific perturbation, so the strict count is a ceiling. The 65.2% from the earlier card is the union of strict and partial success, not a closure rate.

![Strict endpoint results](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/benchmark-v7-paper.png)

Single sample, single agent model. Section 6 of the paper lists what would move these numbers: extra samples, a second model, and human spot checks. Offline tests in this revision are engineering checks, not benchmark results.


### Second model (preliminary): doubao-seed-evolving

A second 24-task run with Codex + doubao-seed-evolving is still in progress. At this snapshot, **11/24 trials have valid scores** (mean 0.705, median 0.750, range 0.324–0.982). Tasks 01 and 07 are 2-hour timeout-graded partials; 10 was rate-limited and 13 was still running; 14–24 were still pending. This is a partial run, not a finished leaderboard.

| Outcome | Tasks | Share |
|---|---|---|
| Strict full-chain supported | 0 | 0.0% |
| Two-link partial success | 7 | 63.6% |
| Calibrated open success | 1 | 9.1% |
| Neither | 3 | 27.3% |

The controlled comparison uses the **9 tasks with valid scores in both runs** (01–06, 08, 09, 11): mean 0.711 for step-5 vs 0.742 for doubao (+0.031); neither model closes the chain in this subset. The figure is a 9-task paired subset generated before task 12 finished; the partial-results files include task 12.

![Paired model comparison](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/model-comparison-v1-generated.png)

Partial results: [`JSON`](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/results/frontier-codex-doubao-seed-evolving-v6-partial.json) · [`CSV`](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/results/frontier-codex-doubao-seed-evolving-v6-partial.csv).

## Deliverables and reward v6

The agent must write executable analysis and **`/app/proof/report.md`**, a Markdown report of at least 200 bytes. Code belongs in `/app/analysis` or `/app/proof`; report-only submissions cannot succeed.

The two evidence links are clipped independently at rubric-specific ceilings:

\[
R=G[0.40\min(d,c_d)+0.35\min(g,c_g)+0.15p+0.10h_{\rm eff}],
\]

with \(p=0.6m+0.4\delta\) and \(h_{\rm eff}=0.6h(1-o)+0.4\delta\), where \(\delta\) is the delivery score and \(o\) the overclaim penalty.

- Strict full-chain success requires report and code, method ≥3/5, both links ≥3/5, one sufficiently strong link, honesty ≥3/5 and a `supported` full-chain verdict.
- Two-link partial success (code name `positive_success`) meets the same link, method and honesty floors but leaves the full chain `inconclusive`.
- `calibrated_open_success` separately recognizes a valid, honest `inconclusive` analysis with weaker evidence; `calibrated_negative_success` is an alias of it, and a supported `refuted` verdict does not count as a success.
- A `supported` verdict on a link whose clipped score is below 3/5 reduces honesty.
- Established answer lookup, fabrication or absence of real computation triggers a hard gate.

The suite is not a negative-control set; positive and calibrated-open outcomes are never collapsed into one accuracy number.

## Judging

Each task's rubric sets `mode = "freehand"`: the verifier runs FreeHand **in place** over `/app`, where `/app/proof` and `/app/analysis` are mounted. The judge walks whatever formats the agent produced, reads `proof/trajectory.json`, and returns per-angle rubric scores and per-link levels as strict JSON — no file list is handed to it.

FreeHand is the only judge: if the binary is missing or the API fails, the verifier raises instead of grading with another protocol. The verifier image is minimal and its egress is allowlisted to the judge endpoint, so a submission cannot fetch an answer while being graded.

## Use

```bash
git clone https://github.com/scalingx666-ai/frontier-life-science-1.0.git
cd frontier-life-science-1.0
cp .env.example .env
# Set OPENAI_API_KEY and JUDGE_API_KEY.
./bench/run.sh
```

Each task contains `instruction.md`, `task.toml`, `environment/` and `tests/`. The complete per-task ceiling table is in the repository README. Design rules and pitfalls are in `AGENTS.md`; contribution checks are in `CONTRIBUTING.md`.

## Citation and provenance

```bibtex
@misc{scaling2026frontier,
  title  = {Can Frontier Models and Agent Harnesses Prove the Disease--Target--Drug Evidence Chain?},
  author = {Scaling},
  year   = {2026},
  note   = {Frontier Life Science Bench 1.0. Independent Researcher},
  url    = {https://github.com/scalingx666-ai/frontier-life-science-1.0}
}
```

Task text, verifier code and documentation retain the repository license. Upstream datasets, papers, structures and annotations retain their own licenses and terms. This benchmark is not clinical validation and must not be used for medical decisions. If used for training, hold out evaluation tasks and cite the evaluated commit.
