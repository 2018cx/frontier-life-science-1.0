# Six-configuration evaluation (DeepSeek-V4.1-Flash-1214 judge)

This directory contains the six-configuration batch (198 scores); the additional
three-configuration batch (Kimi-K3.1-Pro, DeepSeek-V4.1-Flash-1214-high, Grok-4.7-high;
99 scores) is in [../deepseek-judge-three](../deepseek-judge-three/README.md), and the
combined 297-score table is used by the paper figures.

All 198 rollouts (6 agent configurations × 33 tasks) were scored once each with the
official FreeHand verifier path (`tests/verify/run.py`, FreeHand 0.1.5, low reasoning
effort, one sample, 900 s per-sample timeout, DeepSeek-V4.1-Flash-1214 judge model
`deepseek-v4-1-flash-1214-261214` served by the Ark API). The six configurations are
five base models (doubao-seed-evolving, GLM-5.4, MiniMax-M4, DeepSeek-V4.1-Flash-1214
and gpt-6.2-sol) plus `gpt-6.3-astra-xhigh` (gpt-6.3-astra at xhigh reasoning effort).
Each rollout was materialized as `proof/report.md`, `proof/trajectory.json` and
`analysis/` (from the rollout's `code/`) and graded against its task rubric with the
same verdict schema, hard gates and Reward arithmetic as the benchmark verifier. The
judge model is identical to the DeepSeek-V4.1-Flash-1214 agent entry, so that row is
self-judged and should be read with that caveat. The table is ranked by strict
full-chain closures (the primary endpoint); ties are broken by mean Reward.

| Rank | Configuration | Rollouts | Mean Reward | Strict | Partial | Open | Neither | Gates (A/N) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | gpt-6.2-sol | 33 | 0.788 | **9** | 18 | 4 | 2 | 1 / 0 |
| 2 | MiniMax-M4 | 33 | **0.819** | 5 | 25 | 3 | 0 | 0 / 0 |
| 3 | doubao-seed-evolving | 33 | 0.798 | 5 | 26 | 0 | 2 | 0 / 0 |
| 4 | gpt-6.3-astra-xhigh | 33 | 0.778 | 3 | 19 | 6 | 5 | 1 / 0 |
| 5 | DeepSeek-V4.1-Flash-1214 | 33 | 0.726 | 3 | 20 | 2 | 8 | 1 / 0 |
| 6 | GLM-5.4 | 33 | 0.547 | 1 | 14 | 5 | 13 | 0 / 4 |

Partial = two-link partial success (`positive_success` but not strict); Open =
`calibrated_open_success`; Neither = neither success flag. Gates are answer lookup /
no real computation; fabricated results = 0 everywhere. Strict closures total 26 of
198 scores; gates fire on 7 rollouts (answer lookup 3, no real computation 4).

Configuration note: `gpt-6.3-astra-xhigh` ran the gpt-6.3-astra base model at
`reasoning_effort = xhigh`; its rollout metadata are released under
`rollouts/gpt-6.3-astra-xhigh/`.

Files:

- `scores.csv`: one row per rollout with reward, flags, gates, four rubric dimensions,
  code-file count and elapsed time.
- `deepseek.jsonl`: one full validated verdict record per line (dimensions, hard gates,
  verdicts, prompt hash, submission statistics).
- `comparison.csv`: 33 tasks × 6 configurations reward matrix.
- `check_results.py`: offline verifier that recomputes every reward and flag from the
  released verdicts (no model calls).

The earlier three-model, two-judge (Kimi-K3.1-Pro / GLM-5.3) re-evaluation remains in
[../model-comparison](../model-comparison/README.md) and is used only as a
judge-dependence subset in the paper.
