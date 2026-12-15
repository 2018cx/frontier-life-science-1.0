# Two judges on 56 published rollouts

This independent evaluation covers all 23 Step-5 and 33 Doubao Seed Evolving
rollouts in dev0.1 at `03e81a469e7365b829a5c91e18b9728a9471060b`.
The original 47 submissions and their rubrics are unchanged from
`ad12dda0f16077a1aaef56b459cf12ab45febfb1`. Both judges scored each
submission once. They agreed on 47 of 56 full-chain decisions.

## All available tasks

| Judge | Agent | Runs | Mean Reward v7 | Positive | Strict | Calibrated open |
|---|---|---:|---:|---:|---:|---:|
| Kimi-K3.1-Pro | Step-5 | 23 | 0.76409 | 15 | 1 | 5 |
| Kimi-K3.1-Pro | Doubao Seed Evolving | 33 | 0.76473 | 26 | 3 | 2 |
| GLM-5.3 | Step-5 | 23 | 0.82426 | 19 | 4 | 1 |
| GLM-5.3 | Doubao Seed Evolving | 33 | 0.86873 | 31 | 5 | 1 |

The two agents cover different tasks. Use the matched table for direct
comparisons. The all-run means include the incomplete Doubao task 20.

## Results on 22 matched tasks

| Judge | Agent | Mean Reward v7 | Positive | Strict | Calibrated open | Wins / ties / losses |
|---|---|---:|---:|---:|---:|---:|
| Kimi-K3.1-Pro | Step-5 | 0.76418 | 14 | 1 | 5 | 5 / 1 / 16 |
| Kimi-K3.1-Pro | Doubao Seed Evolving | 0.80227 | 19 | 3 | 2 | 16 / 1 / 5 |
| GLM-5.3 | Step-5 | 0.83073 | 19 | 4 | 1 | 2 / 6 / 14 |
| GLM-5.3 | Doubao Seed Evolving | 0.88418 | 22 | 3 | 0 | 14 / 6 / 2 |

A win means higher reward on the same task. Strict success requires positive
success and a supported full-chain verdict. On the original 47 runs the two judges
agreed on 41 full-chain decisions. Their largest difference was Doubao task 24.
Kimi treated the use of curated disease annotations as answer lookup (0).
GLM treated them as background annotations (0.832).

The original rollout bundle contains 23 Step-5 and 24 Doubao Seed Evolving submissions.
Task 07 lacks a Step-5 run. Task 20 has a reconstructed Doubao trajectory
without separate analysis files. The table excludes both tasks for both
agents. The extension below has no paired Step-5 submissions.

## Doubao extension, tasks 25–33

| Task | Kimi reward | GLM reward | Kimi full chain | GLM full chain |
|---|---:|---:|---|---|
| 25-fabry-gla-migalastat | 0.890 | 1.000 | inconclusive | inconclusive |
| 26-hfref-sglt2-dapagliflozin | 0.820 | 0.920 | inconclusive | inconclusive |
| 27-influenza-pa-baloxavir | 0.752 | 0.920 | inconclusive | supported |
| 28-hae-klkb1-lanadelumab | 0.000 | 1.000 | supported | inconclusive |
| 29-ascvd-acly-bempedoic-acid | 0.664 | 0.762 | inconclusive | inconclusive |
| 30-pkd-pklr-mitapivat | 0.902 | 0.850 | inconclusive | supported |
| 31-hcm-myh7-mavacamten | 0.820 | 0.850 | inconclusive | inconclusive |
| 32-alzheimer-mapt-sildenafil | 0.762 | 0.850 | inconclusive | inconclusive |
| 33-asthma-nos2-beclomethasone | 0.842 | 0.860 | inconclusive | inconclusive |

For 25–27 the recovered reports, scripts and trajectories matched the
newly published files byte for byte, so we retained their earlier verdicts.
Both judges evaluated 28–33 from the newly released rollouts. We excluded
upstream scores and judge outputs from the inputs. The extension has no
Step-5 submissions.

Task 28 produced the largest difference across all 56 submissions. Kimi
triggered the answer-lookup gate because it judged the mechanism to rely
on curated annotations. GLM treated those annotations as permissible and
awarded full marks on every dimension. A full reward does not imply
strict success since GLM marked the full chain inconclusive.

## Protocol and limitations

Each judge produced one valid sample per rollout using FreeHand 0.1.5
with low reasoning effort, an 18-turn limit and the repository's task
rubrics, verdict validation and ceiling-free Reward v7. The Python adapter
replaced shell execution with a read-only viewer for listing, reading,
literal search and trajectory ranges. It returned verdict JSON directly.
No submitted code was executed. This adaptation differs from the container
protocol used for the published benchmark.

Ten submissions used a prefix limit for long trajectory selections. The
other 46 used per-step excerpts with a turn reminder. Each paired judge
run used the same viewer variant, submission, rubric and prompt. Kimi
retried Doubao 02 after the turn limit and 29 after an invalid score.
GLM retried Doubao 28 after malformed JSON. Scores use
the first valid verdict. Single samples do not measure sampling variance.

Both judges inspected reports and trajectories across all 56 submissions.
Of 55 submissions with separate analysis files, Kimi read or searched
files in 55 and GLM in 26. Counts reflect nonempty viewer responses,
excluding directory listings. The trajectory can also contain code.
Some GLM commands used unsupported shell syntax. Differences in inspection
behavior may affect the comparison.

## Files and offline verification

- [scores.csv](scores.csv) contains all 112 scores, gate decisions, success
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
  used at evaluation time. For 25–33 the mapping uses `proof/` and
  `analysis/` paths and LF line endings from the pinned revision.

## Check the results

With Python 3.11 or newer, run the following from the repository root.
The default mode uses recorded delivery counts for 25–33 because the
base branch lacks these rollouts. It validates all verdicts, recomputes
112 rewards and success flags, checks paired fingerprints, and prints
all-run means and matched win counts without making model calls.

```sh
python results/rejudge-kimi-glm-v7/check_results.py
```

To validate each extension file against its recorded fingerprint, supply
the rollouts directory from the pinned dev0.1 checkout.

```sh
python results/rejudge-kimi-glm-v7/check_results.py --rollouts /path/to/dev-checkout/rollouts
```
