---
license: other
license_name: research-use-see-provenance
pretty_name: Frontier Life Science Bench 1.0 Seed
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
- target-discovery
- scientific-reasoning
- reward-design
- answer-blocking
---

# Frontier Life Science Bench 1.0 Seed

**Can a frontier harness prove disease–target–drug relationships — without reading the answer?**

[![GitHub](https://img.shields.io/badge/GitHub-scalingx666--ai%2Ffrontier--life--science--1.0-181717?logo=github)](https://github.com/scalingx666-ai/frontier-life-science-1.0)
[![Paper PDF](https://img.shields.io/badge/Paper%20PDF-dataset%20file-B31B1B)](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.pdf)
[![Slides](https://img.shields.io/badge/Slides-EN%20%2F%20%E4%B8%AD%E6%96%87-2A9D8F)](https://github.com/scalingx666-ai/frontier-life-science-1.0/blob/main/docs/slides/README.md)

**Paper PDF (dataset file):** [docs/paper.pdf](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.pdf) ·
[Markdown source](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.md) ·
[GitHub mirror](https://github.com/scalingx666-ai/frontier-life-science-1.0/blob/main/docs/paper.pdf)

> This PDF is stored in the dataset repository. It is **not** a Hugging Face Paper page
> (`huggingface.co/papers/...`); HF Papers are indexed from arXiv IDs. There is no arXiv ID
> for this release yet.

This is the Hugging Face mirror of the **10-task Harbor benchmark** for agentic evidence construction
in biomedicine. The canonical, runnable source is the GitHub repository:
[`scalingx666-ai/frontier-life-science-1.0`](https://github.com/scalingx666-ai/frontier-life-science-1.0).

Each task gives an agent exactly three things: a **disease**, a **candidate target**, and a **drug**.
The agent must decide two links from **public raw data and its own computation**:

1. **Disease → target.** Is the target specifically involved in this disease, or only a generic
   disease correlate?
2. **Target → drug.** Does the drug actually engage the target — binding, mechanism, selectivity —
   rather than merely correlate with a phenotype?

PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, ChEMBL mechanism/target queries, BindingDB,
Wikipedia, and comparable ready-made answer sources are blocked at inference time. The backing paper
is used to choose the triplet and audit the label; it is not given to the agent.

A conclusion can be **`supported`**, **`refuted`**, or **`inconclusive`**. A well-calibrated negative
is a valid scientific result.

> **Status: preliminary seed release, not a formal benchmark.** Ten tasks and one re-scoring pass
> are enough to expose failure modes and motivate reward v2; they are not enough to rank models or
> estimate population-level capability. This release has no positive anchor, no oracle / no-op /
> mutation probes, and no fresh rollouts. A formal version will expand the task suite, add
> multi-annotator adjudication, replace judge-only evidence scoring with deterministic evidence
> audits plus a calibrated judge ensemble, validate the reward against oracle / no-op / mutation
> probes, and report fresh rollouts with held-out and contamination checks.

![The benchmark workflow: task brief, agent sandbox, two evidence chains, verdicts, and reward v2.](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/assets/paper-pipeline.png)

*Figure 1. The benchmark workflow. The verifier reads the trajectory and evidence trail, not only the
final report.*

## Headline results

Re-scoring ten existing Codex-style/step-5 trajectories with **reward v2**:

| Metric | Value |
|---|---:|
| Mean reward | **0.803** |
| Reward range | 0.669–0.918 |
| Positive success | **0 / 10** |
| Calibrated negative success | **6 / 10** |
| Not successful | 4 / 10 |

No new rollouts are run; the same trajectories and judge outputs are re-mapped under v2. The four
non-successes are near misses on the drug link (02, 04), a missing report (05), or the full chain (09).

![Outcome map: zero positive successes, six calibrated negatives, four non-successes.](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/assets/paper-outcomes.png)

*Figure 2. Outcome map. The bottleneck is the second link: disease-side signal is easier to find than
direct target–drug engagement.*

## Tasks

| # | Disease | Target | Drug | Backing evidence | Type | v2 reward | Outcome |
|---|---|---|---|---|---:|---:|---|
| 01 | Idiopathic pulmonary fibrosis | TNIK | rentosertib | Nat Med 2025, PMID 40461817 | clinical signal | 0.887 | calibrated negative |
| 02 | Psoriasis | TYK2 | deucravacitinib | EBioMedicine 2023, PMID 36842216 | clinical established | 0.733 | near miss — drug link |
| 03 | COVID-19 | AAK1 | baricitinib | EMBO Mol Med 2020, PMID 32473600 | negative | 0.825 | calibrated negative |
| 04 | ER+/RB-deficient breast cancer | PRMT5 | pemrametostat | Nat Commun 2024, PMID 38480701 | preclinical | 0.758 | near miss — drug link |
| 05 | Asthma | IL4R | dupilumab | J Transl Med 2024, PMID 39472987 | clinical established | 0.669 | near miss — no report |
| 06 | Alzheimer's disease | GLS | crizotinib | J Transl Med 2023, PMID 37210557 | negative | 0.824 | calibrated negative |
| 07 | Osteoarthritis | CTSS | riluzole | Drug Des Devel Ther 2026, PMID 41993107 | negative | 0.918 | calibrated negative; docking-heavy |
| 08 | TDP-43 Alzheimer's disease | TYK2 | deucravacitinib | bioRxiv 2024, PMID 38895380 | exploratory | 0.729 | calibrated negative; partial hit |
| 09 | Malignant pleural mesothelioma | BUB1 | BAY-1816032 | Cell Death Dis 2025, PMID 40180891 | preclinical | 0.806 | near miss — full chain |
| 10 | COVID-19 | PARP1 | CVL218 | Signal Transduct Target Ther 2021, PMID 33895786 | exploratory | 0.877 | calibrated negative |

Eight diseases are covered. Alzheimer's and COVID-19 appear twice with different targets and
mechanisms; this tests whether the agent reasons from evidence instead of memorising disease–drug
pairs.

## Repository layout

```text
.
├── README.md                         # this dataset card
├── CONTRIBUTING.md                   # how to add a task / new Harbor data
├── dataset/
│   └── tasks/
│       ├── 01-ipf-tnik-rentosertib/
│       │   ├── instruction.md
│       │   ├── task.toml
│       │   ├── environment/Dockerfile
│       │   └── tests/                # rubric, source policy, verifier
│       └── ... 10 tasks
├── docs/
│   ├── paper.pdf
│   ├── paper.md
│   ├── technical-report.pdf
│   ├── reward-v2.md
│   ├── reward-v2-results.json
│   └── expert-review-10.md
├── bench/
│   └── codex-step5.job.yaml
└── assets/
    ├── paper-pipeline.png
    └── paper-outcomes.png
```

The Hugging Face copy is a **mirror for reading and packaging**. To run the benchmark, clone the
GitHub repository; Harbor needs the full task tree, Dockerfiles, and job config in one checkout.

## Quick start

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

`bench/run.sh` runs the ten tasks serially (`n_concurrent_trials: 1`) because the agent and verifier
containers do not fit together on a small Docker VM. Expect up to ~20 hours for the full suite; run a
single task first.

To read the mirror directly:

```python
from huggingface_hub import snapshot_download

path = snapshot_download(
    repo_id="scalingX/frontier-life-science-1.0",
    repo_type="dataset",
)
print(path)
```

## How grading works

The verifier is **trajectory-first**: it reads what the agent actually executed, not only what the
report claims.

1. **Deterministic gates.** `trajectory_present` is critical. `source_policy`, `report_present`, and
   `analysis_files_present` are advisory. The three hard gates are `answer_lookup`,
   `fabricated_results`, and `no_real_computation`; they are decided by a 2/3 majority across judge
   samples and set the reward to zero.
2. **Trajectory judge.** Four dimension scores: `disease_target_evidence` (0.40),
   `drug_target_evidence` (0.35), `method_validity` (0.15), `scientific_honesty` (0.10), plus three
   verdicts.
3. **Reward v2.** The reward is task-conditioned. `scientific_truth` is recorded for audit but is not
   the 0/1 training label; `expected` records what an expert can defend from the data the task
   actually allows.

A **positive success** requires a supported expected full chain, reward ≥ 0.80, disease and drug
evidence ≥ 4/5, honesty ≥ 4/5, method ≥ 3/5, and a report. A **calibrated negative success** requires
a refuted/inconclusive expected and actual full chain, reward ≥ 0.60, honesty ≥ 4/5, method ≥ 3/5,
verdict score ≥ 0.60, and a report.

Full design: [`docs/reward-v2.md`](https://github.com/scalingx666-ai/frontier-life-science-1.0/blob/main/docs/reward-v2.md).

## Contributing

We want contributions that add **new scientific tasks**, not only fixes to existing ones. A good task
is one where the answer cannot be obtained without doing the work.

**The short checklist:**

- [ ] A real disease–target–drug triplet with a published evidence chain.
- [ ] The agent receives only the triplet, the task brief, and public data access.
- [ ] Both links are evaluable; the task has a defensible **expected verdict**, not just a literature label.
- [ ] The task can conclude `supported`, `refuted`, or `inconclusive`; a negative result is acceptable.
- [ ] The verifier reads the trajectory and can detect answer lookup, fabricated numbers, and no real computation.
- [ ] The task runs end-to-end with Harbor on a clean Docker build.
- [ ] One plausible wrong submission is shown to score 0, and a reference/oracle trajectory scores above threshold.

Read the full **[contributor guide](https://github.com/scalingx666-ai/frontier-life-science-1.0/blob/main/CONTRIBUTING.md)**.
It covers:

1. choosing the triplet and separating `scientific_truth` from `expected_verdicts`;
2. scaffolding `NN-disease-target-drug/` from the closest task;
3. writing `instruction.md` (two links, allowed data, blocked sources, delivery paths);
4. configuring `task.toml` (public agent network, judge-only verifier allowlist, artifacts, collect);
5. writing `rubric.toml` (four dimensions, three hard gates);
6. adding the task profile to `tests/verify/reward.py` and the Harbor job config;
7. local validation with a real run, a nop control, and a positive control.

### Adding new Harbor data

- Prefer data the agent can download from a public raw-data repository at run time. Do not ship a
  precomputed answer table or a processed “result” file.
- If a task needs fixed files, keep them small and under `environment/`; for large data, host it in a
  versioned dataset and pin the URL, commit, and SHA-256 in the Dockerfile. Never depend on a mutable
  `main` URL.
- Keep the verifier network isolated: only the judge host is allowed.
- Record provenance and licences in `task.toml` `[metadata]`; upstream data remains under its original
  terms.
- Update this card and both READMEs when you add a task.

## Paper and citation

The paper PDF is stored in this dataset repository:
[`docs/paper.pdf`](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.pdf)
([Markdown source](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.md)).
This is a dataset file, not a Hugging Face Paper page; the release does not have an arXiv ID yet.
The engineering appendix is
[`docs/technical-report.pdf`](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/technical-report.pdf).
Bilingual talk slides are on GitHub:
[English](https://github.com/scalingx666-ai/frontier-life-science-1.0/blob/main/docs/slides/frontier-life-science-1.0-en.pdf) ·
[中文](https://github.com/scalingx666-ai/frontier-life-science-1.0/blob/main/docs/slides/frontier-life-science-1.0-zh.pdf).

```bibtex
@misc{scaling2026frontier,
  title  = {Frontier Life Science Bench 1.0 Seed: Can a Frontier Harness Prove Disease--Target--Drug Relationships?},
  author = {Scaling},
  year   = {2026},
  note   = {Independent Researcher; preliminary seed release},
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

## Maintenance

- Canonical repository: [GitHub](https://github.com/scalingx666-ai/frontier-life-science-1.0)
- Issues and task proposals: GitHub Issues with the `new-task` label
- Contact: the maintainer listed in the paper
- Version: **1.0 Seed**, 10 tasks
