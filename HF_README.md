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

This dataset contains **33 self-contained Harbor tasks**: the original 24-task primary set and nine extension tasks (25–33) with separately reported Doubao scores. Each gives a disease, a candidate target and a drug, and asks the agent to assess the disease–target and target–drug links from public raw data and executable analysis. There is no expected-verdict label and no reward for guessing one. Tasks 06 and 07 explicitly allow an open or contradicting result when direct engagement is unsupported.

![Reward-v7 workflow](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/paper-pipeline-v7.png)

## Results

### Original 24-task sweep under the sealed judge

Two Codex agents under one harness and one judge: step-5 (23 tasks) and doubao-seed-evolving (24 tasks). Both runs use FreeHand with the same judge model, ceiling-free **Reward v7**, one sample per task.

| Outcome | step-5 (23 tasks) | doubao (24 tasks) |
|---|---|---|
| **Strict full-chain supported** | **0** | **2 (8.3%)** |
| Two-link partial success | 17 (73.9%) | 20 (83.3%) |
| Calibrated open success | 5 (21.7%) | 1 (4.2%) |
| Neither | 1 (4.3%) | 1 (4.2%) |

Mean reward **0.790** (step-5, median 0.820, range 0.672–0.930) and **0.817** (doubao, median 0.832, range 0.098–1.000). Paired over the 23 common tasks the difference is **+0.041** (doubao wins 16, loses 2, ties 5). Excluding the task-20 collection failure, the means are **0.792** and **0.848**.

No step-5 submission closes the chain. The two doubao closures are **13** (CML / BCR-ABL1 / imatinib) and **15** (EGFR-mutant NSCLC / EGFR / osimertinib). **05 and 13 tie at 0.982 with the same 5/5/4/5 profile, but only 13 is supported; 11 scores 1.000 and does not close; 15 closes at 0.832.** Reward is not proof.

![Paired per-task results](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/benchmark-v8-paper.png)

![Same score, different verdict](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/case-05-13-v8-paper.png)

![Same judge, two agents](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/model-comparison-v8-paper.png)

Protocol notes. Step-5 completed 23 of 24 tasks; task 07 was interrupted by an API rate limit and is absent from its column. Task 01 exceeded the default two-hour budget and was re-run with a four-hour cap, finishing in 3h29m. In the doubao run, task 20 lost its analysis tree during artifact collection (report retained, `/app/analysis` and `trajectory.json` missing); its 0.098 is a collection failure, not the agent's scientific result, and it is excluded from the paired mean. Section 6 of the paper lists what would move these numbers: more judge models, repeated samples and human adjudication near the strict boundary.

### Extension tasks and independent multi-model comparison

The nine extension tasks 25–33 were run and judged under the same sealed FreeHand / doubao-seed-evolving protocol: mean reward **0.852**, **9/9 two-link partial**, no strict closure and no hard-gate or overclaim penalty. They use a separate denominator and are not merged into the original 24-task table.

The dataset also publishes **122 rollouts**: 23 Step-5, 33 Doubao, 33 GLM-5.4 and 33 MiniMax-M4. The latter two are Codex-CLI contributed runs at medium reasoning effort. Every rollout was scored once by **Kimi-K3.1-Pro** and once by **GLM-5.3**, giving 244 Reward-v7 scores. Those judges used FreeHand 0.1.5 with a read-only artifact viewer and did not execute submitted code; this is an independent sensitivity analysis, not the sealed verifier-container protocol or the original Doubao-judge main sweep.

| Agent | Kimi, 23 shared | GLM, 23 shared | Kimi, all | GLM, all |
|---|---:|---:|---:|---:|
| Step-5 | 0.764 | 0.824 | 0.764 (23) | 0.824 (23) |
| Doubao | 0.799 | **0.877** | 0.765 (33) | 0.869 (33) |
| GLM-5.4 | 0.659 | 0.729 | 0.529 (33) | 0.589 (33) |
| MiniMax-M4 | **0.845** | 0.868 | 0.815 (33) | **0.870** (33) |

Shared means use 23 tasks with all eight scores (01–24 except 07); all-available means include timeouts, missing reports and collection failures. The judges agree on **104/122 full-chain verdicts (85.2%)**, but individual rewards can differ sharply after gate decisions. All results are single samples; the small Doubao/MiniMax-M4 gap is not a stable ranking.

![Four-model shared-task means](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/results/model-comparison-2026-12-16/figures/01-shared-task-means.png)

Files: [comparison.csv](results/rejudge-kimi-glm-v7/comparison.csv) · [244 scores](results/rejudge-kimi-glm-v7/scores.csv) · [rollout index](rollouts/INDEX.json). The 66 GLM-5.4/MiniMax-M4 rows have null official-sealed-judge rewards until that judging pass is run.

## Deliverables and reward v7

The agent must write executable analysis and **`/app/proof/report.md`**, a Markdown report of at least 200 bytes. Code belongs in `/app/analysis` or `/app/proof`; report-only submissions cannot succeed.

Both raw link levels are used directly. The earlier per-task evidence ceilings were removed because a submission that actually proves the chain could be capped below the strict threshold by an a-priori ceiling.

\[
R=G\left[0.40d+0.35g+0.15p+0.10h_{\rm eff}\right],\quad
p=0.6m+0.4\delta,\quad h_{\rm eff}=0.6h(1-o)+0.4\delta
\]

- **Floor.** `positive_success` requires both links ≥0.6, at least one link ≥0.8, method ≥0.6, honesty ≥0.6 and \(R\ge0.49\).
- **Strict full-chain success** adds a `supported` full-chain verdict. This is the primary endpoint.
- **Two-link partial success** (code name `positive_success`) meets the same floors but leaves the full chain `inconclusive`.
- **`calibrated_open_success`** separately recognizes a valid, honest `inconclusive` analysis with a weakest link below 0.6.
- **Refuted** chains are recorded separately and enter no success class.
- **Overclaiming** above the weakest link reduces effective honesty.
- Established answer lookup, fabrication or absence of real computation triggers a hard gate.

The suite is not a negative-control set; positive and calibrated-open outcomes are never collapsed into one accuracy number.

## Judging

Each task's rubric sets `mode = "freehand"`: the verifier runs FreeHand **in place** over `/app`, where `/app/proof` and `/app/analysis` are mounted. The judge walks whatever formats the agent produced, reads the trajectory, and returns per-angle rubric scores, three hard gates and per-link plus full-chain verdicts as strict JSON — no file list is handed to it.

Both released runs are judged by `doubao-seed-evolving` through an OpenAI-compatible endpoint, reasoning effort low, one sample, 40-minute timeout per submission. The previous revision used a step-5 judge; all stored step-5 artifacts were re-judged with the new judge rather than mixing judges across rows.

FreeHand is the only judge: if the binary is missing or the API fails, the verifier raises instead of grading with another protocol. The verifier image is minimal and its egress is allowlisted to the judge endpoint, so a submission cannot fetch an answer while being graded.

## Use

```bash
git clone https://github.com/scalingx666-ai/frontier-life-science-1.0.git
cd frontier-life-science-1.0
cp .env.example .env   # fill OPENAI_API_KEY, JUDGE_API_KEY, JUDGE_BASE_URL, JUDGE_MODEL
harbor run -c bench/codex-doubao-seed-evolving.job.yaml --env-file .env -y
```

Each trial runs the agent in its own container; Harbor then starts that task's separate verifier container, which reads `/app` and `/logs/agent/trajectory.json`, runs the FreeHand judge, and writes `verifier/score_breakdown.json` and `verifier/reward.json`. To re-judge trials already saved under the git-ignored local `jobs/` tree without re-running the agent, use `bench/rejudge_all_v7x3.py`; to reproduce a score from a published rollout without `jobs/`, follow the verifier-container recipe in the GitHub README. The verifier image installs only `freehand-ai==0.1.5` and allowlists the judge host via `task.toml`; credentials come from the environment only.

Each task contains `instruction.md`, `task.toml`, `environment/` and `tests/`. Design rules and pitfalls are in `AGENTS.md`; contribution checks are in `CONTRIBUTING.md`.

## Released results

- [`results/frontier-doubao-judge-v8.json`](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/results/frontier-doubao-judge-v8.json) · [`CSV`](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/results/frontier-doubao-judge-v8.csv): aggregate for both runs (47 verdicts).
- [`docs/assets/trajectory-analysis.csv`](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/assets/trajectory-analysis.csv) · [`trajectory-gaps.json`](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/assets/trajectory-gaps.json): the 23 step-5 trajectories and the task-level gap coding.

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
