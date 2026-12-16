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

**Authors:** Scaling\* (corresponding), Jincheng Wang, YaxuanHu, zqxie, 2018cx, Haodong Li. \*Contact: scalingx666@gmail.com. Author order follows contribution; contributions are listed in the paper.

[GitHub](https://github.com/scalingx666-ai/frontier-life-science-1.0) · [Paper PDF](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.pdf) · [LaTeX](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.tex)

This dataset contains **33 self-contained Harbor tasks**, all scored in one parallel three-model comparison (see Results below). Each gives a disease, a candidate target and a drug, and asks the agent to assess the disease–target and target–drug links from public raw data and executable analysis. There is no expected-verdict label and no reward for guessing one. Tasks 06 and 07 explicitly allow an open or contradicting result when direct engagement is unsupported.

![Reward workflow](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/figure-pipeline.png)

## Results

Three Codex-CLI agent models are compared in parallel across 99 rollouts on all 33 tasks: doubao-seed-evolving (the model identifier passed to the API), GLM-5.4 and MiniMax-M4. Every rollout is scored once by each of two independent judges, Kimi-K3.1-Pro and GLM-5.3, using FreeHand 0.1.5 with a read-only artifact viewer (no submitted code executed): 198 Reward scores on identical inputs.

| Agent | Rollouts | Kimi · 33 tasks | GLM · 33 tasks | Mean | Strict K/G |
|---|---:|---:|---:|---:|---:|
| MiniMax-M4 | 33 | **0.815** | **0.870** | **0.842** | 1 / 6 |
| doubao-seed-evolving | 33 | 0.765 | 0.869 | 0.817 | 3 / 5 |
| GLM-5.4 | 33 | 0.529 | 0.589 | 0.559 | 1 / 2 |

All three models cover the same 33 tasks, so the means include timeouts, missing reports and collection failures; Mean is the average of the two judge means and Strict K/G counts strict full-chain successes under Kimi / GLM. MiniMax-M4 ranks first under both judges, doubao-seed-evolving second and GLM-5.4 third, but the top gap is 0.050 under Kimi and only 0.001 under GLM. GLM-5.3 is more generous on every agent (mean difference +0.055 to +0.104). The judges agree on 84 of 99 full-chain verdicts (84.8%), but exact-reward correlations for doubao-seed-evolving and MiniMax-M4 are only 0.32 and 0.28, driven by hard-gate calls; all 13 no-real-computation gates fall on GLM-5.4.

**Four findings beyond the ranking.** Models are methodologically fluent but evidentially weak (method 3.92 and honesty 4.85 vs 3.49/3.65 for the two links; only 18/198 scores strict, 4/99 rollouts strict under both judges); disease–target is the weaker link and judge leniency concentrates on method validity (+0.58) and disease–target (+0.34) rather than target–drug (+0.09); task identity explains 29.6% of variance versus 22.5% for model and 1.8% for judge, while excluding gated runs lifts GLM-5.4 from 0.529/0.589 to 0.698/0.694; and model separation concentrates in tasks 25–33 (range 0.68 vs 0.21 on 01–24).

![Benchmark ranking on the 33 tasks](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/figure-leaderboard.png)

*Ranking on all 33 tasks under each judge; bars are sorted, with rank and mean Reward printed.*

![Outcome composition](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/figure-outcome-mix.png)

![Four findings from the 198 scores](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/figure-insights.png)

Files: [comparison.csv](results/model-comparison/comparison.csv) · [198 three-model scores](results/model-comparison/scores.csv) · [rollout index](rollouts/INDEX.json).

## Evaluation configuration

### Agent rollouts

All three models ran through Codex CLI 0.174.0 on all 33 tasks, one rollout per task per model, hosted web search disabled, `wire_api = "responses"`. Task containers: 2 CPUs, 6 GB RAM, 20 GB disk, no GPU, public network; `[agent] timeout_sec = 7200` (2 h); separate verifier container `[verifier] timeout_sec = 5400`.

| Field | doubao-seed-evolving | GLM-5.4 | MiniMax-M4 |
|---|---|---|---|
| Job `model_name` | `doubao-seed-evolving` | `glm-5.4` | `minimax-m4` |
| Trajectory model ID | `doubao-seed-evolving` | `GLM-5.4-baidu-oneapi` | `MiniMax-M4-baidu-oneapi` |
| Provider / gateway | `doubao_ark` · `https://ark.cn-beijing.volces.com/api/v3` | `codex_mixin` · `http://192.168.64.1:18856/v1` | `codex_mixin` · `http://192.168.64.1:18856/v1` |
| Context window | 1,048,576 | 1,000,000 | 1,000,000 |
| Auto-compaction token limit | 900,000 | 900,000 | 900,000 |
| Reasoning effort | not set in job YAML (Codex CLI default) | `medium` (33/33 `result.json`) | `medium` (33/33 `result.json`) |
| Hosted web search | disabled | disabled | disabled |
| Max observed single-request input | 244,103 tokens | 280,973 tokens | 680,800 tokens |
| Source | `bench/codex-doubao-seed-evolving.job.yaml` | `rollouts/glm-5.4/*/result.json` + trajectory config dump | `rollouts/minimax-m4/*/result.json` + trajectory config dump |

```yaml
# doubao-seed-evolving (bench/codex-doubao-seed-evolving.job.yaml)
agents:
  - name: codex
    model_name: doubao-seed-evolving
    base_url: https://ark.cn-beijing.volces.com/api/v3
    kwargs:
      disable_web_search: true
      config:
        model_provider: doubao_ark
        model_context_window: 1048576
        model_auto_compact_token_limit: 900000
        model_providers:
          doubao_ark:
            name: Doubao Ark
            base_url: https://ark.cn-beijing.volces.com/api/v3
            wire_api: responses
            supports_websockets: false
            env_key: OPENAI_API_KEY
```

```yaml
# GLM-5.4: model_name: glm-5.4  (trajectory model: GLM-5.4-baidu-oneapi)
# MiniMax-M4: model_name: minimax-m4 (trajectory model: MiniMax-M4-baidu-oneapi)
agents:
  - name: codex
    model_name: glm-5.4
    kwargs:
      reasoning_effort: medium
      disable_web_search: true
      config:
        model_provider: codex_mixin
        model_context_window: 1000000
        model_auto_compact_token_limit: 900000
        web_search: disabled
        show_raw_agent_reasoning: true
        model_catalog_json: /etc/codex-mixin/mixin-models.json
        model_providers:
          codex_mixin:
            name: Codex Mixin
            base_url: http://192.168.64.1:18856/v1   # recorded gateway; replace with yours
            wire_api: responses
            supports_websockets: false
            env_key: OPENAI_API_KEY
```

### Judges

| Field | Configuration |
|---|---|
| Judge models | `Kimi-K3.1-Pro` and `GLM-5.3`, one independent pass each (198 scores = 99 rollouts × 2) |
| Harness | FreeHand 0.1.5 (`freehand-ai==0.1.5`), `--provider openai-chat` |
| Reasoning effort | `low` (`--effort low`) |
| Samples | 1 per rollout per judge; up to 2 attempts on invalid JSON/timeout, first valid verdict kept |
| Turn limit | 18 turns |
| Per-sample timeout | 2,400 s (40 min) |
| Temperature | 0.0 |
| Dimensions | `disease_target_evidence`, `drug_target_evidence`, `method_validity`, `scientific_honesty`, each 0–5 |
| Hard gates | `answer_lookup`, `fabricated_results`, `no_real_computation` |
| Artifact viewer | read-only; no submitted code executed (5 doubao rollouts prefix-limit view, 94 per-step excerpts; both judges saw the same variant) |

Reference judge invocation: `freehand -p "$GRADING_PROMPT" --model "$JUDGE_MODEL" --provider openai-chat --api-base "$JUDGE_BASE_URL" --api-key-env JUDGE_API_KEY --json --effort low`. Credentials and endpoint come from `JUDGE_API_KEY`, `JUDGE_BASE_URL`, `JUDGE_MODEL`; defaults in `tests/verify/run.py` and each task's `tests/rubric.toml`.


## Deliverables and reward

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

The parallel comparison scores all 99 rollouts with two independent judges, `Kimi-K3.1-Pro` and `GLM-5.3`, using FreeHand 0.1.5, low reasoning effort, one sample per rollout and a read-only artifact viewer (no submitted code executed). The benchmark verifier runs the same FreeHand protocol inside a sealed-egress container.

FreeHand is the only judge: if the binary is missing or the API fails, the verifier raises instead of grading with another protocol. The verifier image is minimal and its egress is allowlisted to the judge endpoint, so a submission cannot fetch an answer while being graded.

## Use

```bash
git clone https://github.com/scalingx666-ai/frontier-life-science-1.0.git
cd frontier-life-science-1.0
cp .env.example .env   # fill OPENAI_API_KEY, JUDGE_API_KEY, JUDGE_BASE_URL, JUDGE_MODEL
harbor run -c bench/codex-doubao-seed-evolving.job.yaml --env-file .env -y
```

Each trial runs the agent in its own container; Harbor then starts that task's separate verifier container, which reads `/app` and `/logs/agent/trajectory.json`, runs the FreeHand judge, and writes `verifier/score_breakdown.json` and `verifier/reward.json`. To reproduce a score from a published rollout, follow the verifier-container recipe in the GitHub README. The verifier image installs only `freehand-ai==0.1.5` and allowlists the judge host via `task.toml`; credentials come from the environment only.

Each task contains `instruction.md`, `task.toml`, `environment/` and `tests/`. Design rules and pitfalls are in `AGENTS.md`; contribution checks are in `CONTRIBUTING.md`.

## Released results

- [scores.csv](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/results/model-comparison/scores.csv) · [comparison.csv](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/results/model-comparison/comparison.csv): all 198 reported three-model scores and the task-level pairs.
- [rollouts/INDEX.json](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/rollouts/INDEX.json): the released rollout bundles.
- [paper.pdf](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.pdf) · [paper.tex](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.tex).

## Citation and provenance

```bibtex
@misc{scaling2026frontier,
  title  = {Can Frontier Models and Agent Harnesses Prove the Disease--Target--Drug Evidence Chain?},
  author = {Scaling and Jincheng Wang and YaxuanHu and zqxie and 2018cx and Haodong Li},
  year   = {2026},
  note   = {Frontier Life Science Bench 1.0. Independent Researcher},
  url    = {https://github.com/scalingx666-ai/frontier-life-science-1.0}
}
```

Task text, verifier code and documentation retain the repository license. Upstream datasets, papers, structures and annotations retain their own licenses and terms. This benchmark is not clinical validation and must not be used for medical decisions. If used for training, hold out evaluation tasks and cite the evaluated commit.
