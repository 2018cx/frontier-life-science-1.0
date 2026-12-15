# Paired re-evaluation of 47 published rollouts

This independent evaluation compares Kimi-K3.1-Pro and GLM-5.3 as judges of
the same [published submissions](../../rollouts/) at commit
`ad12dda0f16077a1aaef56b459cf12ab45febfb1`. It leaves the published baseline intact.

## Results on 22 matched tasks

| Judge | Agent | Mean Reward v7 | Positive | Strict | Calibrated open | Wins / ties / losses |
|---|---|---:|---:|---:|---:|---:|
| Kimi-K3.1-Pro | Step-5 | 0.76418 | 14 | 1 | 5 | 5 / 1 / 16 |
| Kimi-K3.1-Pro | Doubao Seed Evolving | 0.80227 | 19 | 3 | 2 | 16 / 1 / 5 |
| GLM-5.3 | Step-5 | 0.83073 | 19 | 4 | 1 | 2 / 6 / 14 |
| GLM-5.3 | Doubao Seed Evolving | 0.88418 | 22 | 3 | 0 | 14 / 6 / 2 |

A win means higher reward on the same task. Strict success requires positive
success and a supported full-chain verdict. The two judges agreed on 41 of
47 full-chain verdicts. The largest reward difference was Doubao task 24.
Kimi treated the use of curated disease annotations as answer lookup (0).
GLM treated them as background annotations (0.832).

The release contains 23 Step-5 and 24 Doubao Seed Evolving submissions.
Task 07 lacks a Step-5 run. Task 20 has a reconstructed Doubao trajectory
without separate analysis files. The table excludes both tasks for both
agents. The files retain every available run. Tasks 25–33 are outside this set.

## Protocol and limitations

Each judge produced one valid sample per rollout using FreeHand 0.1.5
with low reasoning effort, an 18-turn limit and the repository's task
rubrics, verdict validation and ceiling-free Reward v7. The Python adapter
replaced shell execution with a read-only viewer for listing, reading,
literal search and trajectory ranges. It returned verdict JSON directly.
No submitted code was executed. This adaptation differs from the container
protocol used for the published benchmark.

Ten submissions used a prefix limit for long trajectory selections. The
other 37 used per-step excerpts with a turn reminder. Each paired judge
run used the same viewer variant, submission, rubric and prompt. One
Kimi run on Doubao 02 reached the turn limit and was retried. Scores use
the first valid verdict. Single samples do not measure sampling variance.

Both judges inspected reports and trajectories across all 47 submissions.
Of 46 submissions with separate analysis files, Kimi read or searched
files in 46 and GLM in 21. Counts reflect nonempty viewer responses,
excluding directory listings. The trajectory can also contain code.
Some GLM commands used unsupported shell syntax. Differences in inspection
behavior may affect the comparison.

## Files and offline verification

- [scores.csv](scores.csv) contains all 94 scores, gate decisions, success
  flags and counts. Filter on `comparison_eligible` for the matched set.
- [kimi.jsonl](kimi.jsonl) and [glm.jsonl](glm.jsonl) contain one validated
  verdict per line in the corresponding CSV order, with evidence, reasons,
  trial IDs, SHA-256 fingerprints and usage for each successful session.
  Cost figures are FreeHand estimates. Public database hostnames and one
  scientific abbreviation are expanded or generalized in the prose.
  Scores, gates and verdict labels are unchanged.
- Each trial lives under `rollouts/<agent>/<trial>` using the CSV agent name.
  Submission hashes cover a sorted JSON mapping of relative file names to
  SHA-256 hashes of the original checkout bytes. Line endings can vary by
  checkout. Rubric and prompt hashes refer to the files and rendered text
  used at evaluation time.

Run from the repository root with Python 3.11 or newer.

```sh
python results/rejudge-kimi-glm-v7/check_results.py
```

The check reads the published artifacts, validates the verdicts, recomputes
the 94 rewards and success flags, compares the recorded input fingerprints
across judges and prints paired means and win counts. It requires no model calls.
