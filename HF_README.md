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

**Authors:** Scaling\*† (project leader, corresponding author; Independent Researcher), Jincheng Wang\* (Anhui University), Xiao Cui (University of Science and Technology of China), Yaxuan Hu (Harbin Institute of Technology, Shenzhen), Haodong Li (The Chinese University of Hong Kong), zequn xie (Zhejiang University), Ziqi Liu (Carnegie Mellon University). \*These authors contributed equally to this work. †Project leader and corresponding author: scalingx666@gmail.com. Author order follows contribution. Contributions are listed in the paper.

[GitHub](https://github.com/scalingx666-ai/frontier-life-science-1.0) · [Paper PDF](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.pdf) · [LaTeX](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.tex)

This dataset contains **33 self-contained Harbor tasks**, all scored in one unified seven-configuration comparison (see Results below). Each gives a disease, a candidate target and a drug, and asks the agent to assess the disease–target and target–drug links from public raw data and executable analysis. There is no expected-verdict label and no reward for guessing one. Tasks 06 and 07 explicitly allow an open or contradicting result when direct engagement is unsupported.

![Reward workflow](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/figure-pipeline.png)

## Results

Seven Codex-CLI agent configurations are compared in one unified run across 231 rollouts on all 33 tasks: six base models (doubao-seed-evolving, GLM-5.4, MiniMax-M4, DeepSeek-V4.1-Flash-1214, gpt-6.3-astra and gpt-6.2-sol) plus gpt-6.3-astra-xhigh (gpt-6.3-astra at xhigh reasoning effort). Every rollout is scored once with the official FreeHand verifier path by DeepSeek-V4.1-Flash-1214 as judge (FreeHand 0.1.5, low effort, one sample): 231 Reward scores.

| Rank | Agent | Rollouts | Mean | Strict | Partial | Open | Neither |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1 | gpt-6.2-sol | 33 | 0.788 | **9** | 18 | 4 | 2 |
| 2 | MiniMax-M4 | 33 | **0.819** | 5 | 25 | 3 | 0 |
| 3 | doubao-seed-evolving | 33 | 0.798 | 5 | 26 | 0 | 2 |
| 4 | gpt-6.3-astra | 33 | 0.616 | 4 | 8 | 12 | 9 |
| 5 | gpt-6.3-astra-xhigh | 33 | 0.778 | 3 | 19 | 6 | 5 |
| 6 | DeepSeek-V4.1-Flash-1214 | 33 | 0.726 | 3 | 20 | 2 | 8 |
| 7 | GLM-5.4 | 33 | 0.547 | 1 | 14 | 5 | 13 |

All seven configurations cover the same 33 tasks, so the means include timeouts, missing reports and collection failures. Ranked by strict full-chain closure (ties broken by mean Reward), gpt-6.2-sol ranks first (9/33 strict; mean 0.788), MiniMax-M4 second (5; 0.819), doubao-seed-evolving third (5; 0.798), gpt-6.3-astra fourth (4; 0.616), gpt-6.3-astra-xhigh fifth (3; 0.778), DeepSeek-V4.1-Flash-1214 sixth (3; 0.726) and GLM-5.4 seventh (1; 0.547). The mean and strict endpoints disagree: gpt-6.2-sol ranks first by strict closures while third by mean, whereas MiniMax-M4 has the highest mean (0.819); the four highest means span only 0.041. The DeepSeek judge is identical to one evaluated entry; a three-model Kimi-K3.1-Pro/GLM-5.3 two-judge subset reproduces the same top-three order and bounds judge dependence.

**Four findings beyond the ranking.** Models are methodologically fluent but evidentially weak (method 3.85 and honesty 4.85 vs 3.35/3.47 for the two links; only 30/231 scores strict); disease–target is the weaker link (82 vs 48, 101 ties) and six of seven configurations score target–drug above disease–target (xhigh ties at 3.76); task identity explains 20.3% of variance versus 21.0% for configuration, while excluding 9 gated runs lifts GLM-5.4 from 0.547 to 0.622 and gpt-6.3-astra from 0.616 to 0.655; and model separation concentrates in tasks 25–33 (0.681 vs 0.741 on 01–24, within-task range 0.689 vs 0.403).

![Final benchmark ranking on the 33 tasks](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/figure-leaderboard.png)

*Final benchmark ranking of seven configurations on all 33 tasks under the DeepSeek-V4.1-Flash-1214 FreeHand judge; bars show strict full-chain closures (/33), ordered by strict count with ties broken by mean Reward, and mean Reward is printed at the right.*

![Outcome composition](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/figure-outcome-mix.png)

![Four findings from the 231 scores](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/figure-insights.png)

Files: [comparison.csv](results/deepseek-judge/comparison.csv) · [231 seven-configuration scores](results/deepseek-judge/scores.csv) · [offline checker](results/deepseek-judge/check_results.py) · [rollout index](rollouts/INDEX.json).

## Evaluation configuration

### Agent rollouts

All seven configurations ran through Codex CLI 0.174.0 on all 33 tasks, one rollout per task per configuration, hosted web search disabled, `wire_api = "responses"`. Task containers: 2 CPUs, 6 GB RAM, 20 GB disk, no GPU, public network; `[agent] timeout_sec = 7200` (2 h); separate verifier container `[verifier] timeout_sec = 5400`.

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

The three newer base models (`deepseek-v4.1-flash-1214`, `gpt-6.3-astra`, `gpt-6.2-sol`) ran 33 rollouts each through the same Codex CLI 0.174.0 harness with `reasoning_effort: medium` recorded in their `result.json`; trajectory model IDs are `DeepSeek-V4.1-Flash-1214-baidu-oneapi`, `gpt-6.3-astra-baidu-oneapi` and `gpt-6.2-sol-baidu-oneapi`. `gpt-6.3-astra-xhigh` ran the same base model and harness at `reasoning_effort: xhigh`, recorded in `rollouts/gpt-6.3-astra-xhigh/*/result.json`.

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

| Field | Primary unified judge | Three-model judge subset |
|---|---|---|
| Judge models | `DeepSeek-V4.1-Flash-1214` (API model `deepseek-v4-1-flash-1214-261214`, Ark API) | `Kimi-K3.1-Pro` and `GLM-5.3` |
| Coverage | all 231 rollouts (7 configurations × 33), 231 scores | 99 rollouts (3 models × 33), 198 scores |
| Harness | official `tests/verify/run.py` FreeHand path, FreeHand 0.1.5, `--provider openai-chat` | FreeHand 0.1.5, read-only artifact viewer |
| Reasoning effort | `low` | `low` |
| Samples | 1 per rollout | 1 per rollout per judge; up to 2 attempts on invalid JSON/timeout, first valid verdict kept |
| Timeout / turns | 900 s per sample | 2,400 s per sample, 18-turn limit |
| Temperature | 0.0 (task rubrics) | 0.0 (task rubrics) |
| Dimensions | `disease_target_evidence`, `drug_target_evidence`, `method_validity`, `scientific_honesty`, each 0–5 | same |
| Hard gates | `answer_lookup`, `fabricated_results`, `no_real_computation` | same |
| Artifact viewer | read-only copy of the submission tree; no submitted code executed | read-only viewer; 5 doubao rollouts prefix-limit view, 94 per-step excerpts; both judges saw the same variant |
| Caveat | judge model identical to the DeepSeek-V4.1-Flash-1214 agent entry (self-judged) | GLM-5.3 shares a family with GLM-5.4 |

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

The unified seven-configuration comparison scores all 231 rollouts once with the official FreeHand verifier path and `DeepSeek-V4.1-Flash-1214` as judge (231 scores); the three-model subset was also scored by `Kimi-K3.1-Pro` and `GLM-5.3` (198 extra scores) to measure judge dependence. The benchmark verifier runs the same FreeHand protocol inside a sealed-egress container.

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

- [scores.csv](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/results/deepseek-judge/scores.csv) · [comparison.csv](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/results/deepseek-judge/comparison.csv): all 231 unified seven-configuration scores and the task-level matrix; the three-model two-judge subset remains in [results/model-comparison](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/tree/main/results/model-comparison).
- [rollouts/INDEX.json](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/rollouts/INDEX.json): the released rollout bundles.
- [paper.pdf](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.pdf) · [paper.tex](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.tex).

## Citation and provenance

```bibtex
@misc{scaling2026frontier,
  title  = {Can Frontier Models and Agent Harnesses Prove the Disease--Target--Drug Evidence Chain?},
  author = {Scaling and Jincheng Wang and Xiao Cui and Yaxuan Hu and Haodong Li and zequn xie and Ziqi Liu},
  year   = {2026},
  note   = {Frontier Life Science Bench 1.0. Independent Researcher},
  url    = {https://github.com/scalingx666-ai/frontier-life-science-1.0}
}
```

Task text, verifier code and documentation retain the repository license. Upstream datasets, papers, structures and annotations retain their own licenses and terms. This benchmark is not clinical validation and must not be used for medical decisions. If used for training, hold out evaluation tasks and cite the evaluated commit.
