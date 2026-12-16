# Can Frontier Models and Agent Harnesses Prove the Disease–Target–Drug Evidence Chain?

**Frontier Life Science Bench 1.0.** An agent is given a disease, a candidate target and a drug, and must rebuild the evidence chain from public raw data without being handed the conclusion.

[![GitHub](https://img.shields.io/badge/GitHub-scalingx666--ai%2Ffrontier--life--science--1.0-181717?logo=github)](https://github.com/scalingx666-ai/frontier-life-science-1.0)
[![Paper](https://img.shields.io/badge/Paper-PDF%20%C2%B7%20LaTeX-B31B1B)](docs/paper.pdf)
[![Harbor](https://img.shields.io/badge/Harbor-33%20tasks-4B5563)](https://github.com/harbor-framework/harbor)

[English](README.md) | [中文](README.zh-CN.md)

## What this benchmark measures

Each of the 33 Harbor tasks supplies a disease, a candidate target and a drug. The agent must use public raw data and its own code to assess two links:

1. **Disease → target:** is the target mechanistically involved, or merely associated with disease tissue?
2. **Target → drug:** does the drug engage or modulate that target, or only reverse a downstream phenotype?

The submission must include executable analysis and a Markdown report at **`/app/proof/report.md`** (at least 200 bytes). Code belongs in `/app/analysis` or `/app/proof`. A report without code cannot succeed, regardless of its conclusions.

The benchmark has **no `expected_verdict` field and no points for guessing a label**. Most triplets are established or plausible claims to reconstruct. Tasks 06 and 07 deliberately permit an open or contradicting result when direct engagement is not supported. The public source policy is **audited**, not a claim of perfect network isolation.

![Reward-v7 workflow](docs/assets/paper-pipeline-v7.png)

## Results

### Original 24-task sweep under the sealed judge

Two Codex agents under one harness and one judge: step-5 (23 tasks) and doubao-seed-evolving (24 tasks). Both runs use FreeHand with the same judge model, ceiling-free **Reward v7**, one sample per task.

| Outcome | step-5 (23 tasks) | doubao (24 tasks) |
|---|---|---|
| **Strict full-chain supported** | **0** | **2 (8.3%)** |
| Two-link partial success | 17 (73.9%) | 20 (83.3%) |
| Calibrated open success | 5 (21.7%) | 1 (4.2%) |
| Neither | 1 (4.3%) | 1 (4.2%) |

Mean reward **0.790** (step-5, median 0.820, range 0.672–0.930) and **0.817** (doubao, median 0.832, range 0.098–1.000). Paired over the 23 common tasks the difference is **+0.041**, with doubao ahead on 16, behind on 2 and tied on 5. Excluding the task-20 collection failure, the means are **0.792** and **0.848**.

No step-5 submission closes the chain. The two doubao closures are **13** (CML / BCR-ABL1 / imatinib) and **15** (EGFR-mutant NSCLC / EGFR / osimertinib). 05 and 13 tie at **0.982** with the *same* 5/5/4/5 profile, but only 13 is supported; **11** scores **1.000** and does not close; **15** closes at **0.832**. Reward is not proof.

![Paired per-task results](docs/assets/benchmark-v8-paper.png)

![Same score, different verdict](docs/assets/case-05-13-v8-paper.png)

![Same judge, two agents](docs/assets/model-comparison-v8-paper.png)

Protocol notes. Step-5 completed 23 of 24 tasks; task 07 was interrupted by an API rate limit and is absent from its column. Task 01 exceeded the default two-hour budget and was re-run with a four-hour cap, finishing in 3h29m. In the doubao run, task 20 lost its analysis tree during artifact collection (report retained, `/app/analysis` and `trajectory.json` missing); its 0.098 is a collection failure, not the agent's scientific result, and it is excluded from the paired mean. Section 6 of the paper lists what would move these numbers: more judge models, repeated samples and human adjudication near the strict boundary.

### Extension tasks and independent multi-model comparison

The suite now contains **33 tasks**. For the nine extension tasks 25–33, Doubao-seed-evolving was run and judged under the same sealed FreeHand / doubao-seed-evolving protocol: mean reward **0.852**, with **9/9 two-link partial**, no strict closure, and no hard gate or overclaim penalty. These tasks use a separate denominator and are not folded into the original 24-task means.

Sixty-six contributed rollouts add **GLM-5.4** and **MiniMax-M4** (33 each, Codex CLI, medium reasoning effort). Together with the 23 step-5 and 33 Doubao runs, this gives **122 rollouts**. Every rollout was then scored once by two independent judges, **Kimi-K3.1-Pro** and **GLM-5.3**, using FreeHand 0.1.5 with a read-only artifact viewer; no submitted code was executed. This is an independent re-evaluation, **not** the sealed verifier-container protocol and not the original doubao-judge sweep.

| Agent | Kimi, 23 shared | GLM, 23 shared | Kimi, all available | GLM, all available |
|---|---:|---:|---:|---:|
| Step-5 | 0.764 | 0.824 | 0.764 (n=23) | 0.824 (n=23) |
| Doubao | 0.799 | **0.877** | 0.765 (n=33) | 0.869 (n=33) |
| GLM-5.4 | 0.659 | 0.729 | 0.529 (n=33) | 0.589 (n=33) |
| MiniMax-M4 | **0.845** | 0.868 | 0.815 (n=33) | **0.870** (n=33) |

The shared columns use the 23 tasks with all eight model/judge scores (01–24 except 07); all-available means include timeouts, missing reports and collection failures. The two judges agree on **104/122 full-chain verdicts (85.2%)**, but exact rewards can differ sharply when a hard gate or evidence level changes. These are single samples, so the small gap between Doubao and MiniMax-M4 is not a stable ranking.

![Four-model shared-task means](results/model-comparison-2026-12-16/figures/01-shared-task-means.png)

Data: [four-model comparison](results/rejudge-kimi-glm-v7/comparison.csv) · [244 detailed scores](results/rejudge-kimi-glm-v7/scores.csv) · [visual report](results/model-comparison-2026-12-16/index.html). The 66 GLM-5.4/MiniMax-M4 rollouts remain unjudged by the official sealed protocol; their null reward rows in `rollouts/INDEX.json` refer only to that official sweep.

## Reward v7 (ceiling-free)

For each link, the judge assigns an integer evidence level from 0–5. Both raw levels are used directly; the earlier per-task ceilings were removed because a submission that actually proves the chain could be capped below the strict threshold by an a-priori ceiling.

\[
R=G\left[0.40d+0.35g+0.15p+0.10h_{\rm eff}\right],\quad
p=0.6m+0.4\delta,\quad h_{\rm eff}=0.6h(1-o)+0.4\delta
\]

where the four dimension scores are divided by 5 before weighting, \(\delta\) is 1 for report plus code (0.5 for report only), \(o\) is the overclaim penalty, and \(G\) is the deterministic hard-gate multiplier.

- **Floor.** `positive_success` requires both links ≥0.6, at least one link ≥0.8, method ≥0.6, honesty ≥0.6 and \(R\ge0.49\).
- **Strict full-chain success.** The floors above plus a `supported` full-chain verdict. This is the primary endpoint.
- **Two-link partial success.** The same floors, but an `inconclusive` full chain. The code name is `positive_success`; the paper calls it partial because it does not require closure.
- **Calibrated open success.** A separate outcome for a real report and code, valid method and honesty, weakest link <0.6 and an `inconclusive` verdict. It does not masquerade as positive support.
- **Refuted.** Recorded and reported separately; it enters no success class.
- **Overclaiming.** Claiming support while the weakest link is below 0.6 reduces effective honesty.
- **Hard gates.** Answer lookup, fabricated results and no real computation zero the reward when established by the judging protocol.

Strict, partial, calibrated-open and refuted outcomes are reported separately. There is no aggregate “negative-control accuracy” from a suite that is not designed as a set of negative controls.

## Judging

Each task's rubric sets `mode = "freehand"`: the verifier runs FreeHand **in place** over `/app`, where `/app/proof` and `/app/analysis` are mounted, so the judge opens whatever format the agent produced instead of being handed a file list. It walks the submission itself, reads the trajectory, and returns per-angle rubric scores, three hard gates and per-link plus full-chain verdicts as strict JSON. FreeHand is the only judge: if the binary is not installed the verifier raises instead of grading with a different protocol.

Both released runs are judged by `doubao-seed-evolving` through an OpenAI-compatible endpoint, reasoning effort low, one sample, 40-minute timeout per submission. The previous revision used a step-5 judge; all stored step-5 artifacts were re-judged with the new judge rather than mixing judges across rows.

The verifier image is deliberately minimal and its egress is allowlisted to the judge endpoint only, so nothing in a submission can fetch an answer while it is being graded.

### Reproducing a judge score from a published rollout

You do not need the 63 GB local `jobs/` working tree (git-ignored: it holds downloaded raw data, indexes and per-run containers); the published `rollouts/` bundles contain everything the judge reads. The reported scores are produced **inside the per-task verifier container**, whose sealed egress is part of the scoring contract, so that container is the only supported way to reproduce a score. Running the verifier Python directly on the host is not a valid reproduction: it skips the separate-container network allowlist that prevents a submission from fetching an answer while graded.

The verifier image is defined per task in `<task>/tests/Dockerfile` and pins `freehand-ai==0.1.5`; it mounts `/app` (the submission) and `/logs` (the harness trajectory). Build it and mount a rollout in the same layout Harbor produces. Only Docker and the endpoint credentials are needed on the host; nothing judge-related is installed there:

```bash
# 1. build the pinned verifier image for the task (e.g. task 30)
docker build -t fls-verify-30 30-pkd-pklr-mitapivat/tests

# 2. reconstruct the Harbor layout from the flat rollout bundle
R=rollouts/doubao/30-pkd-pklr-mitapivat__eTgfim8
S=$(mktemp -d)
mkdir -p "$S/app/proof" "$S/app/analysis" "$S/logs/agent"
cp "$R/report.md" "$S/app/proof/"
cp "$R/trajectory.json" "$S/logs/agent/"
cp -R "$R/code/." "$S/app/analysis/"

# 3. run the verifier entry point inside the container; JUDGE_* are injected, never baked in
export JUDGE_API_KEY=<your key>
export JUDGE_MODEL=doubao-seed-evolving
export JUDGE_BASE_URL=https://ark.cn-beijing.volces.com/api/v3
docker run --rm \
  -e JUDGE_API_KEY="$JUDGE_API_KEY" \
  -e JUDGE_BASE_URL="$JUDGE_BASE_URL" \
  -e JUDGE_MODEL="$JUDGE_MODEL" \
  -v "$S/app":/app -v "$S/logs":/logs fls-verify-30 \
  bash -lc "cp /logs/agent/trajectory.json /app/proof/ && /tests/test.sh"
# score lands in $S/logs/verifier/score_breakdown.json
```

The task-level `task.toml` sets `allowed_hosts = ["co.air-outer.com"]` for the verifier. Under Harbor, override the allowlist for a different gateway without editing the task, e.g. `harbor run -c <job.yaml> --allow-verifier-host ark.cn-beijing.volces.com --verifier-env JUDGE_BASE_URL=https://ark.cn-beijing.volces.com/api/v3`. When running `docker run` directly as above you control the network yourself; restrict it to the judge endpoint to preserve the sealed-egress contract (e.g. a custom Docker network with no general outbound route except that host).

Two reproducibility caveats:

- **Judge sampling variance.** The judge is an LLM run with `temperature = 0`, one sample and reasoning effort `low`, but it is not bit-deterministic. Re-judging the identical rollout in the same verifier image can move an evidence level by one notch (e.g. a 5 to a 4) while the verdict and hard gates stay the same, so a single-sample reward can differ from the stored number. A fresh container re-judge of task 30 returns 0.832 (4/4/4/5) against the stored 1.0 (5/5/5/5), with the same verdicts and no hard gate fired. The published tables record one sample per run; raise `JUDGE_SAMPLES` to average several and tighten the estimate.
- **Endpoint, not model, may differ.** The 24 published runs were judged through the `co.air-outer.com` gateway; tasks 25-33 and any fresh re-judge use the Ark endpoint because that gateway stopped serving `doubao-seed-evolving` for this account. The judge model, rubric, FreeHand protocol, pinned `freehand-ai` version and Reward v7 formula are identical; only the serving gateway changes.

## The 33 tasks

| # | Disease | Target | Drug |
|---|---|---|---|
| 01 | IPF | TNIK | rentosertib |
| 02 | Psoriasis | TYK2 | deucravacitinib |
| 03 | COVID-19 | AAK1 | baricitinib |
| 04 | Breast cancer | PRMT5 | pemrametostat |
| 05 | Asthma | IL4R | dupilumab |
| 06 | Alzheimer's disease | GLS | crizotinib |
| 07 | Osteoarthritis | CTSS | riluzole |
| 08 | Alzheimer's disease | TYK2 | deucravacitinib |
| 09 | Mesothelioma | BUB1 | BAY-1816032 |
| 10 | COVID-19 | PARP1 | CVL218 |
| 11 | Cystic fibrosis | CFTR F312del | ivacaftor |
| 12 | ccRCC | HIF-2A | belzutifan |
| 13 | CML | BCR-ABL1 | imatinib |
| 14 | HER2+ breast cancer | ERBB2 | trastuzumab |
| 15 | EGFR-mutant NSCLC | EGFR | osimertinib |
| 16 | BRAF melanoma | BRAF | vemurafenib |
| 17 | ATTR-CM | TTR | tafamidis |
| 18 | Migraine | CGRP receptor | erenumab |
| 19 | Allergic rhinitis | HRH1 | chlorphenamine |
| 20 | GERD / peptic ulcer | ATP4A/ATP4B | omeprazole |
| 21 | Pain and fever | PTGS1/PTGS2 | ibuprofen |
| 22 | Asthma | ADRB2 | salbutamol |
| 23 | Hypertension | CACNA1C | nifedipine |
| 24 | Gout | XDH | allopurinol |
| 25 | Fabry disease | GLA | migalastat |
| 26 | HFrEF | SGLT2 (SLC5A2) | dapagliflozin |
| 27 | Influenza A/B | PA endonuclease | baloxavir |
| 28 | Hereditary angioedema | KLKB1 | lanadelumab |
| 29 | ASCVD | ACLY | bempedoic acid |
| 30 | Pyruvate kinase deficiency | PKLR | mitapivat |
| 31 | Hypertrophic cardiomyopathy | MYH7 | mavacamten |
| 32 | Alzheimer's disease | MAPT | sildenafil |
| 33 | Asthma | NOS2 | beclomethasone |

Tasks 25–33 are the extension set added after the original 24-task sweep. They use the same ceiling-free Reward v7 contract and now have their own Doubao scores and rollouts, reported separately above; they are not included in the original 24-task outcome table or paired statistics.

## Run the evaluation

Requirements: Harbor 0.26+, Docker, an agent endpoint and a judge endpoint. The agent image includes RDKit, Biopython, pandas, SciPy and openpyxl; the per-task verifier image installs only `freehand-ai==0.1.5` (see `<task>/tests/Dockerfile`) and runs `tests/test.sh`. Credentials are read from the environment only; they are never written into an image or verdict.

| variable | used by | meaning |
|---|---|---|
| `OPENAI_API_KEY` | agent | key for the model endpoint in the job YAML |
| `JUDGE_API_KEY` | verifier | key for the FreeHand judge endpoint |
| `JUDGE_BASE_URL` | verifier | OpenAI-compatible base URL serving the judge model |
| `JUDGE_MODEL` | verifier | judge model, e.g. `doubao-seed-evolving` (optional `JUDGE_SAMPLES`, default 1) |

### End-to-end: agent plus judge through Harbor

```bash
git clone https://github.com/scalingx666-ai/frontier-life-science-1.0.git
cd frontier-life-science-1.0
cp .env.example .env        # fill the four variables above
harbor run -c bench/codex-doubao-seed-evolving.job.yaml --env-file .env -y
# one task only: copy the job YAML and keep a single `tasks:` entry
```

Each trial runs the agent in its own container. Harbor then starts the separate verifier container for that task, which mounts `/app` (`proof/`, `analysis/`) and `/logs/agent/trajectory.json`, runs the FreeHand judge, and writes `verifier/score_breakdown.json` plus `verifier/reward.json` in the trial directory. `task.toml` allowlists only the judge host; to use another gateway, keep the task untouched and override at run time: `--allow-verifier-host <host> --verifier-env JUDGE_BASE_URL=https://<host>/api/v3`. Other job YAMLs in `bench/` are the batches used for the published sweeps; copy one and edit its `tasks:` list for a different subset.

### Re-judge saved trials (no agent rerun)

`bench/rejudge_all_v7x3.py` re-runs only the verifier on trials saved under the local `jobs/` tree (the tree is git-ignored because it holds downloaded raw data):

```bash
set -a; source .env; set +a
python3 bench/rejudge_all_v7x3.py --workers 1 --samples 1 --runs doubao \
    --only 25-,26-,27-,28-,29-,30-,31-,32-,33- \
    --out results/rejudge-doubao-v8-25-33
python3 bench/aggregate_extension_v8.py --dir results/rejudge-doubao-v8-25-33 \
    --out results/frontier-doubao-judge-v8-25-33.json
```

The original 24-task aggregate is produced by `bench/aggregate_doubao_judge.py`. To reproduce a score from a published rollout without `jobs/`, use the verifier-container recipe under "Reproducing a judge score from a published rollout" above. `results/rejudge-kimi-glm-v7/check_results.py` is an offline checker for the independent Kimi/GLM scores and makes no model calls.

### Offline checks (no judge call)

```bash
python3 -m compileall -q bench */tests/verify
python3 -m unittest discover -s bench -p 'test_*.py'
python3 bench/build_paper_tables.py
(cd <task>/tests && python3 -m verify.run --workspace <app> --logs <logs> --tests . --no-judge)
```

The last command runs the deterministic delivery, source-policy and reward gates only; without the LLM judge it writes `reward: 0` and is a contract check, not a model score.

## Results files

- `results/frontier-doubao-judge-v8.json` and `.csv`: the original 24-task aggregate (47 verdicts), produced by `bench/aggregate_doubao_judge.py`.
- `results/frontier-doubao-judge-v8-25-33.json` and `.csv`: the nine-task Doubao extension table (separate denominator), produced by `bench/aggregate_extension_v8.py`.
- `results/rejudge-doubao-v8/` and `results/rejudge-doubao-v8-25-33/`: per-task `verifier/score_breakdown.json` for the original and extension sweeps.
- `results/rejudge-kimi-glm-v7/`: 244 independent Kimi/GLM scores, comparison table, verdict files and offline checker.
- `results/model-comparison-2026-12-16/`: four-model comparison figures and `index.html` report; `results/independent-reeval-24/` is the non-blind author re-score of the 24 Doubao runs.
- `rollouts/`: 122 published rollout bundles with `INDEX.json`; GLM-5.4/MiniMax-M4 rewards are null until an official sealed judging pass.
- `docs/assets/trajectory-analysis.csv` and `docs/assets/trajectory-gaps.json`: the 23 step-5 trajectories and the task-level gap coding.

## Repository layout

```text
NN-disease-target-drug/
  instruction.md          # public task statement and fixed deliverables
  task.toml               # resources, artifacts and network configuration
  environment/            # agent image
  tests/                  # rubric, gates, source audit, judge, reward v7
bench/                    # Harbor jobs, agentic judge, rescoring, plotting, tests
docs/                     # LaTeX paper, PDF and generated assets
AGENTS.md                 # implementation rules and pitfalls
CONTRIBUTING.md           # task and verifier review workflow
```

Verifier files are intentionally self-contained per task. A consistency test checks the shared implementations rather than importing code from the repository root at verification time.

## Contributing and citation

See [CONTRIBUTING.md](CONTRIBUTING.md) for the review workflow and [AGENTS.md](AGENTS.md) for the detailed contract. New tasks must include an achievable public-data route or an explicit open-evidence rationale, and pass offline delivery and scoring tests.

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
