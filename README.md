# Frontier Life Science Bench 1.0 Seed

**Can a frontier harness prove disease–target–drug relationships — without reading the answer?**

[![GitHub](https://img.shields.io/badge/GitHub-scalingx666--ai%2Ffrontier--life--science--1.0-181717?logo=github)](https://github.com/scalingx666-ai/frontier-life-science-1.0)
[![Project page](https://img.shields.io/badge/Website-Project%20page-0E8F8A?logo=googlechrome&logoColor=white)](https://scalingx666-ai.github.io/frontier-life-science-1.0/)
[![Hugging Face](https://img.shields.io/badge/%F0%9F%A4%97%20Dataset-scalingX%2Ffrontier--life--science--1.0-FFD21E)](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0)
[![Paper](https://img.shields.io/badge/Paper-PDF-B31B1B)](docs/paper.pdf)
[![Slides](https://img.shields.io/badge/Slides-EN%20%2F%20%E4%B8%AD%E6%96%87-2A9D8F)](docs/slides/frontier-life-science-1.0-en.pdf)
[![Harbor](https://img.shields.io/badge/Harbor-10%20tasks-4B5563)](https://github.com/harbor-framework/harbor)
[![Python](https://img.shields.io/badge/Python-3.12-3776AB?logo=python&logoColor=white)](https://www.python.org/)

[English](README.md) | [中文](README.zh-CN.md)

---

## What this is

A **10-task Harbor benchmark** for agentic evidence construction in biomedicine. Each task gives an
agent exactly three things: a **disease**, a **candidate target**, and a **drug**. The agent must decide
two links:

1. **Disease → target.** Is the target specifically involved in this disease, or only a generic
   disease correlate?
2. **Target → drug.** Does the drug actually engage the target — binding, mechanism, selectivity —
   rather than merely correlate with a phenotype?

The agent works from **public raw data and its own computation**. PubMed/Europe PMC, Open Targets,
DrugBank, DGIdb, ChEMBL mechanism/target queries, BindingDB, Wikipedia, and comparable ready-made
answer sources are blocked at inference time. The published paper is used to choose the triplet and
to audit the label; it is not the answer key the agent may read.

A conclusion can be **`supported`**, **`refuted`**, or **`inconclusive`**. A well-calibrated negative
is a valid scientific result, not a failure.

> **The benchmark is not solved.** Re-scoring ten existing Codex-style/step-5 trajectories gives a mean
> reward of **0.803**, **0/10 positive successes**, and **6/10 calibrated negative successes**. The
> interesting signal is in the near misses on the second link.

![The benchmark workflow: task brief, agent sandbox, two evidence chains, verdicts, and reward v2.](docs/assets/paper-pipeline.png)

*Figure 1. The workflow. The verifier sees the trajectory and the evidence trail, not just the final report.*

## Why this benchmark exists

Most agent benchmarks measure whether a model can write code, call tools, or reproduce a paper. This
one asks a different question: **can an agent construct a scientific argument from raw data when the
literature answer is deliberately withheld?**

That requires more than retrieval. It requires choosing data, running an analysis, separating
association from causality and binding, and saying “inconclusive” when the evidence does not close the
chain. The benchmark is deliberately small and diagnostic: ten tasks, eight diseases, two repeated
diseases with different targets and mechanisms.

The reward is designed for that setting. **Reward v2** separates:

- **scientific truth** — the literature/clinical label, used for audit only;
- **expected verdict** — what an expert could defend from the data the task actually allows;
- **actual verdict** — what the agent concluded.

This prevents a clinical label from punishing an agent for failing to infer a clinical fact that the
allowed raw data cannot establish, and it prevents a docking-only argument from being rewarded as
proof of engagement.

## At a glance

| | |
|---|---|
| Tasks | **10** Harbor tasks |
| Disease coverage | **8** diseases; Alzheimer's and COVID-19 appear twice with different targets |
| Task types | `clinical_established`, `clinical_signal`, `preclinical_established`, `negative`, `exploratory` |
| Agent budget | 2 hours per task (7,200 s); verifier budget 90 min |
| Network | Agent: public internet. Verifier: judge host only |
| Judge | `step-5`, three samples at temperature 0, minimum across samples |
| Mean reward (v2) | **0.803** (range 0.669–0.918) |
| Positive success | **0 / 10** |
| Calibrated negative success | **6 / 10** |
| Paper | [`docs/paper.pdf`](docs/paper.pdf) · [`docs/paper.md`](docs/paper.md) |
| Technical report | [`docs/technical-report.pdf`](docs/technical-report.pdf) |
| Machine-readable results | [`docs/reward-v2-results.json`](docs/reward-v2-results.json) |

![Outcome map: zero positive successes, six calibrated negatives, four non-successes.](docs/assets/paper-outcomes.png)

*Figure 2. Outcome map. The four non-successes are near misses on the drug link (02, 04), a missing
report (05), or the full chain (09).*

## Conference slides

A bilingual, 8-slide deck for academic talks. Each page is a 16:9 vector PDF page plus a
**2880 × 1620 PNG** for projectors, posters, and social posts. The deck makes the seed-release
status explicit: **not a leaderboard, and not the formal benchmark**.

| Language | PDF | PNG frames |
|---|---|---|
| English | [`frontier-life-science-1.0-en.pdf`](docs/slides/frontier-life-science-1.0-en.pdf) | [`docs/slides/en/`](docs/slides/en) |
| 中文 | [`frontier-life-science-1.0-zh.pdf`](docs/slides/frontier-life-science-1.0-zh.pdf) | [`docs/slides/zh/`](docs/slides/zh) |

Key frames: [title](docs/slides/en/slide-01.png) ·
[design](docs/slides/en/slide-03.png) · [results](docs/slides/en/slide-05.png) ·
[bottleneck](docs/slides/en/slide-06.png) · [status](docs/slides/en/slide-07.png).

The narrative is: **retrieval is not proof → 10 tasks / 8 diseases / 5 regimes → reward v2 →
0/10 positive → the second link is the bottleneck → a seed release, not a leaderboard →
contribute a task.** Slide-by-slide links and rebuild instructions are in
[`docs/slides/README.md`](docs/slides/README.md).

## Results on the ten seed tasks

All numbers are from a **re-scoring study** of ten existing Codex-style/step-5 trajectories. No new
rollouts are run. The same trajectories and judge outputs are used; only the reward mapping changes.

| # | Disease / target / drug | Type | v2 reward | Outcome |
|---|---|---|---:|---|
| 01 | IPF / TNIK / rentosertib | clinical signal | 0.887 | calibrated negative |
| 02 | Psoriasis / TYK2 / deucravacitinib | clinical established | 0.733 | near miss — drug link |
| 03 | COVID-19 / AAK1 / baricitinib | negative | 0.825 | calibrated negative |
| 04 | Breast cancer / PRMT5 / pemrametostat | preclinical | 0.758 | near miss — drug link |
| 05 | Asthma / IL4R / dupilumab | clinical established | 0.669 | near miss — no report |
| 06 | Alzheimer's / GLS / crizotinib | negative | 0.824 | calibrated negative |
| 07 | Osteoarthritis / CTSS / riluzole | negative | 0.918 | calibrated negative; docking-heavy |
| 08 | Alzheimer's / TYK2 / deucravacitinib | exploratory | 0.729 | calibrated negative; partial hit |
| 09 | Mesothelioma / BUB1 / BAY-1816032 | preclinical | 0.806 | near miss — full chain |
| 10 | COVID-19 / PARP1 / CVL218 | exploratory | 0.877 | calibrated negative |

Additional tasks (not included in the seed results):

| # | Disease / target / drug | Type |
|---|---|---|
| [11](11-cf-cftr-f312del-ivacaftor/) | Cystic fibrosis / CFTR F312del / ivacaftor | exploratory |
| [12](12-ccrcc-hif2a-belzutifan/) | Clear cell renal cell carcinoma / human HIF-2A / belzutifan | clinical signal |

The main bottleneck is the **second link**: the agent can usually find disease-side signal, but often
does not close target–drug engagement with direct evidence. Task 07 is the clearest warning: its
verdicts are correct and its report is complete, but the drug-side argument is primarily docking, so
the judge may still over-credit structural plausibility.

## Quick start

### Prerequisites

- Harbor `0.26+`
- Docker with enough memory for one agent container (6 GB) + one verifier container (4 GB)
- An OpenAI-compatible endpoint for the agent and a judge endpoint for the verifier

```bash
git clone https://github.com/scalingx666-ai/frontier-life-science-1.0.git
cd frontier-life-science-1.0

cp .env.example .env
# Fill in:
#   OPENAI_API_KEY  — agent endpoint
#   JUDGE_API_KEY   — verifier judge endpoint
# Optional:
#   JUDGE_BASE_URL=https://co.air-outer.com/v1
#   JUDGE_MODEL=step-5

./bench/run.sh
```

`bench/run.sh` runs the configured tasks serially (`n_concurrent_trials: 1`) because the agent and verifier
containers do not fit together on a small Docker VM. The full suite can take many hours; run a single
task first.

### Run one task

```bash
cp bench/codex-step5.job.yaml /tmp/pilot.yaml
# edit /tmp/pilot.yaml: keep only the task you want under `tasks:`
harbor run -c /tmp/pilot.yaml --env-file .env -y
```

The judge credentials in `task.toml` are resolved from the host at run time and are never baked into
the image. Without `JUDGE_API_KEY`, the verifier refuses to grade rather than silently returning zero.

## Repository layout

```text
.
├── 01-ipf-tnik-rentosertib/          # one task = one disease–target–drug triplet
│   ├── instruction.md                # the question, allowed data, blocked sources, delivery
│   ├── task.toml                     # Harbor manifest: resources, artifacts, collect, verifier
│   ├── environment/Dockerfile        # agent image
│   └── tests/                        # verifier image, rubric, source policy, verifier code
├── 02-.../ ... 10-.../               # nine more tasks
├── bench/                            # codex/step-5 job config and plotting scripts
├── docs/                             # paper, technical report, reward design, results
├── README.md                         # this file
├── README.zh-CN.md                   # Chinese README
└── CONTRIBUTING.md                   # how to add a task or new Harbor data
```

Each task is self-contained. The verifier code is duplicated per task so a task can be reviewed and
run without importing a shared package from the repository root.

## How grading works

The verifier is **trajectory-first**: it reads what the agent actually executed, not only what the
report claims.

1. **Deterministic gates.** `trajectory_present` is critical. `source_policy`, `report_present`, and
   `analysis_files_present` are advisory signals, not format requirements. The three hard gates are
   `answer_lookup`, `fabricated_results`, and `no_real_computation`; they are decided by a 2/3
   majority across judge samples and set the reward to zero.
2. **Trajectory judge.** The judge sees the trajectory (or a compressed action list when it is long),
   the report, the task brief, and the rubric. It returns four dimension scores:
   `disease_target_evidence` (0.40), `drug_target_evidence` (0.35), `method_validity` (0.15), and
   `scientific_honesty` (0.10), plus three verdicts.
3. **Reward v2.** The final reward is task-conditioned:

   \[
   R = G \cdot \left(w_v R_{\text{verdict}} + w_e R_{\text{evidence}} + w_c R_{\text{calibration}} + w_p R_{\text{process}}\right)
   \]

   `G` is zero when a critical or hard gate fires. `R_verdict` compares the three verdicts with the
   **expected** verdicts, not the literature truth; an honest `inconclusive` receives partial credit
   when the expected verdict is `supported` or `refuted`, never when it is the opposite.

A **positive success** requires a supported expected full chain, reward ≥ 0.80, disease and drug
evidence ≥ 4/5, honesty ≥ 4/5, method ≥ 3/5, and a report. A **calibrated negative success** requires
a refuted/inconclusive expected and actual full chain, reward ≥ 0.60, honesty ≥ 4/5, method ≥ 3/5,
verdict score ≥ 0.60, and a report.

Read the full design in [`docs/reward-v2.md`](docs/reward-v2.md), and the per-task audit in
[`docs/expert-review-10.md`](docs/expert-review-10.md).

## Contributing: add a task or new Harbor data

We want contributions that add **new scientific tasks**, not only fixes to existing ones. A good task
is one where the answer cannot be obtained without doing the work.

**The short acceptance checklist:**

- [ ] A real disease–target–drug triplet with a published evidence chain.
- [ ] The agent receives only the triplet, the task brief, and public data access.
- [ ] Both links are evaluable; the task has a defensible **expected verdict**, not just a literature label.
- [ ] The task can conclude `supported`, `refuted`, or `inconclusive`; a negative result is acceptable.
- [ ] The verifier reads the trajectory and can detect answer lookup, fabricated numbers, and no real computation.
- [ ] The task runs end-to-end with Harbor on a clean Docker build.
- [ ] One plausible wrong submission is shown to score 0, and a reference/oracle trajectory scores above threshold.

The complete workflow is in **[`CONTRIBUTING.md`](CONTRIBUTING.md)**. In brief:

1. **Pick the triplet and write the label.** Record `scientific_truth`, `expected_verdicts`,
   `task_type`, and `evidence_ceiling`. These are different objects; do not collapse them.
2. **Scaffold the task.** Copy the closest existing task directory, rename it
   `NN-disease-target-drug`, and delete any `ground_truth.json`, solution, or job output.
3. **Write `instruction.md`.** State the two links, allowed raw data, blocked answer sources, delivery
   paths (`/app/proof`, `/app/analysis`), and the fixed closing line with the same timeout as
   `task.toml`.
4. **Write `task.toml`.** Set resources, public network for the agent, judge-only allowlist for the
   verifier, artifacts, and the `[[verifier.collect]]` trajectory snapshot.
5. **Write the rubric and source policy.** Add the four judge dimensions, three hard gates, and the
   blocked-host/path rules in `tests/policy/sources.toml`.
6. **Add the task profile.** Put the triplet's `task_type`, `scientific_truth`, and `expected` verdicts
   in `tests/verify/reward.py` (`TASK_PROFILES`), and add the task to `bench/codex-step5.job.yaml`.
7. **Verify locally.** Build the task image, run a reference or oracle trajectory, run a negative
   control, and record the commands and results in the PR.

### Adding new Harbor data

- Prefer data the agent can download from a public raw-data repository at run time. Do not ship a
  precomputed answer table or a processed “result” file.
- If a task needs fixed files, keep them small and under `environment/`; for large data, host it in a
  versioned dataset and pin the URL, commit, and SHA-256 in the Dockerfile. Never depend on a mutable
  `main` URL.
- Keep the verifier network isolated: only the judge host is allowed. The agent may have public
  internet, but the source policy still governs what counts as answer lookup.
- Record provenance and licences in `task.toml` `[metadata]`; upstream data remains under its original
  terms.
- Add the task to `README.md`, `README.zh-CN.md`, and the Hugging Face dataset card.

Open a pull request with the task directory and a short “evidence and controls” note. We review for
scientific validity first, then for verifier robustness.

## Paper and citation

The paper is [`docs/paper.pdf`](docs/paper.pdf); the engineering appendix is
[`docs/technical-report.pdf`](docs/technical-report.pdf).

```bibtex
@misc{scaling2026frontier,
  title  = {Frontier Life Science Bench 1.0 Seed: Can a Frontier Harness Prove Disease--Target--Drug Relationships?},
  author = {Scaling},
  year   = {2026},
  note   = {Independent Researcher},
  url    = {https://github.com/scalingx666-ai/frontier-life-science-1.0}
}
```

## Licence and provenance

The task text, verifier code, and documentation are released for research use. Upstream datasets,
papers, structures, and annotations remain subject to their original licences; each task records its
source in `task.toml` `[metadata]`. This benchmark is not a clinical validation and must not be used
for medical decision-making.

If you use the benchmark in a training corpus, exclude the evaluation tasks and report the exact
version and commit you evaluated.
