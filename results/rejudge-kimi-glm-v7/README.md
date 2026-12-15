# Paired re-evaluation of 50 published rollouts

This independent evaluation compares Kimi-K3.1-Pro and GLM-5.3 as judges of
the same [original submissions](../../rollouts/) and three archived Doubao trials at commit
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

The original rollout bundle contains 23 Step-5 and 24 Doubao Seed Evolving submissions.
Task 07 lacks a Step-5 run. Task 20 has a reconstructed Doubao trajectory
without separate analysis files. The table excludes both tasks for both
agents. The extension below has no paired Step-5 submissions.

## Doubao extension, tasks 25–27

| Task | Kimi reward | GLM reward | Report bytes | Code files |
|---|---:|---:|---:|---:|
| 25 | 0.890 | 1.000 | 16,795 | 8 |
| 26 | 0.820 | 0.920 | 20,907 | 15 |
| 27 | 0.752 | 0.920 | 14,102 | 7 |

The [extension archive](../rejudge-doubao-v8-25-33/doubao/) contains
trajectories for 25–27. Reports and scripts were recovered from recorded
file writes and subsequent text edits without running the logged commands.
The final report lengths match the recorded byte counts and the script
counts match the archived delivery metrics. These checks cannot establish
byte-for-byte identity with the original workspaces. The archived judge
scores were excluded from both judges' inputs. Both judges inspected the
report, trajectory and separate analysis files for all three trials.

Across all 27 available Doubao trials, including the reconstructed task 20,
mean rewards are 0.78689 (Kimi) and 0.87022 (GLM). This is a separate
descriptive summary. Tasks 28–33 have no archived trajectories at this
revision and receive no score.

## Protocol and limitations

Each judge produced one valid sample per rollout using FreeHand 0.1.5
with low reasoning effort, an 18-turn limit and the repository's task
rubrics, verdict validation and ceiling-free Reward v7. The Python adapter
replaced shell execution with a read-only viewer for listing, reading,
literal search and trajectory ranges. It returned verdict JSON directly.
No submitted code was executed. This adaptation differs from the container
protocol used for the published benchmark.

Ten submissions used a prefix limit for long trajectory selections. The
other 40 used per-step excerpts with a turn reminder. Each paired judge
run used the same viewer variant, submission, rubric and prompt. One
Kimi run on Doubao 02 reached the turn limit and was retried. Scores use
the first valid verdict. Single samples do not measure sampling variance.

Both judges inspected reports and trajectories across the original 47 submissions.
Of 46 submissions with separate analysis files, Kimi read or searched
files in 46 and GLM in 21. Counts reflect nonempty viewer responses,
excluding directory listings. The trajectory can also contain code.
Some GLM commands used unsupported shell syntax. Differences in inspection
behavior may affect the comparison.

## Files and offline verification

- [scores.csv](scores.csv) contains all 100 scores, gate decisions, success
  flags and counts. Filter on `comparison_eligible` for the matched set.
- [kimi.jsonl](kimi.jsonl) and [glm.jsonl](glm.jsonl) contain one validated
  verdict per line in the corresponding CSV order, with evidence, reasons,
  trial IDs, SHA-256 fingerprints and usage for each successful session.
  Cost figures are FreeHand estimates. Public database hostnames and one
  scientific abbreviation are expanded or generalized in the prose.
  Scores, gates and verdict labels are unchanged.
- Each original trial lives under `rollouts/<agent>/<trial>` using the CSV agent name.
  Submission hashes cover a sorted JSON mapping of relative file names to
  SHA-256 hashes of the original checkout bytes. Line endings can vary by
  checkout. Rubric and prompt hashes refer to the files and rendered text
  used at evaluation time. For 25–27 the submission mapping uses
  reconstructed proof and analysis paths. The verifier checks the archived
  trajectory hash with LF line endings and uses the archived delivery
  metrics. Report hashes document the reconstructed copies.

Run from the repository root with Python 3.11 or newer.

```sh
python results/rejudge-kimi-glm-v7/check_results.py
```

The check reads the published artifacts, validates the verdicts, recomputes
the 100 rewards and success flags, compares the recorded input fingerprints
across judges and prints paired means and win counts. It requires no model calls.
