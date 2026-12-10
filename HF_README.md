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

# Frontier Life Science Bench 1.0

**Can a frontier agent rebuild a disease–target–drug argument from public data without being handed the conclusion?**

[GitHub](https://github.com/scalingx666-ai/frontier-life-science-1.0) · [Paper PDF](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.pdf) · [LaTeX](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.tex)

This dataset contains **24 self-contained Harbor tasks**. Each gives a disease, a candidate target and a drug, and asks the agent to assess the disease–target and target–drug links from public raw data and executable analysis. There is no expected-verdict label and no reward for guessing one. Tasks 06 and 07 explicitly allow an open or contradicting result when direct engagement is unsupported.

![Reward-v6 workflow](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/paper-pipeline-v6.png)

## Status: no model scores

Earlier measurements used task statements that revealed the discriminating experiments and were withdrawn. The tasks, per-link evidence ceilings, reward and judge protocols have since changed. Offline tests in this revision are engineering checks, not benchmark results. A future evaluation must identify the exact commit and judging protocol.

## Deliverables and reward v6

The agent must write executable analysis and **`/app/proof/report.md`**, a Markdown report of at least 200 bytes. Code belongs in `/app/analysis` or `/app/proof`; report-only submissions cannot succeed.

The two evidence links are clipped independently at rubric-specific ceilings:

\[
R=G[0.40\min(d,c_d)+0.35\min(g,c_g)+0.15m+0.10h_{\rm eff}].
\]

- `positive_success` requires report and code, method ≥3/5, both links ≥3/5, one sufficiently strong link, honesty ≥3/5 and the derived reward threshold.
- `calibrated_open_success` separately recognizes a valid, honest `inconclusive` analysis with weaker evidence.
- Overclaiming beyond a link's achievable evidence reduces honesty.
- Established answer lookup, fabrication or absence of real computation triggers a hard gate.

The suite is not a negative-control set; positive and calibrated-open outcomes are never collapsed into one accuracy number.

## Judging protocols

The default Harbor verifier uses a bounded text judge and a deliberately minimal Python image. Source-policy violations are audited signals, not a claim of perfect network blocking.

The separate agentic protocol uses `bench/judge_agent.py` and FreeHand to inspect the complete submission with a shell. It enforces a strict schema, rejects symlinks, hashes inputs, defaults to three samples, and aggregates dimension minima and majority hard-gate votes. Run it inside a disposable OS-level sandbox; copying a directory is not a sandbox. Install `bench/requirements-judge.txt` and FreeHand separately.

```bash
JUDGE_API_KEY=... python3 bench/judge_agent.py \
  --task 06-alzheimer-gls-crizotinib \
  --workspace /path/to/artifacts/app \
  --out judge/06-alzheimer-gls-crizotinib --samples 3
python3 bench/rescore_agentic.py --judge-dir judge --output results/v6-agentic.json
```

Text-judge and agentic-judge results are separate protocols and must not be pooled.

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
  title  = {Frontier Life Science Bench 1.0},
  author = {Scaling},
  year   = {2026},
  note   = {Independent Researcher},
  url    = {https://github.com/scalingx666-ai/frontier-life-science-1.0}
}
```

Task text, verifier code and documentation retain the repository license. Upstream datasets, papers, structures and annotations retain their own licenses and terms. This benchmark is not clinical validation and must not be used for medical decisions. If used for training, hold out evaluation tasks and cite the evaluated commit.
