# Three models scored by two judges

[Open the task comparison](comparison.csv) for the task-level Reward pairs. Each row
covers one task and each column suffix identifies the judge, Kimi-K3.1-Pro (`kimi`) or
GLM-5.3 (`glm`). A blank means no rollout; a zero is a scored result and counts toward
the mean.

The reported three-model comparison uses 198 validated rows of `scores.csv` (33 tasks ×
three models × two judges): doubao-seed-evolving, GLM-5.4 and MiniMax-M4. The CSV is the
full validated archive; filter on those three agent values for the table below.

| Model | Runs | Kimi | GLM | Mean | Strict K/G |
|---|---:|---:|---:|---:|---:|
| MiniMax-M4 | 33 | 0.81455 | 0.86982 | 0.84218 | 1 / 6 |
| doubao-seed-evolving | 33 | 0.76473 | 0.86873 | 0.81673 | 3 / 5 |
| GLM-5.4 | 33 | 0.52909 | 0.58927 | 0.55918 | 1 / 2 |

All three models cover the same 33 tasks; means include incomplete deliveries.
doubao-seed-evolving task 20 has a reconstructed trajectory without separate analysis
files. GLM-5.4 timed out without reports on tasks 10 and 33. MiniMax-M4 hit a rate limit
after writing its report on task 08. Both judges scored the available artifacts in each
case.

The two judges agree on 84 of 99 full-chain verdicts (84.8%): 27/33 for
doubao-seed-evolving, 29/33 for GLM-5.4 and 28/33 for MiniMax-M4. Exact-reward Pearson
correlations are 0.32, 0.97 and 0.28 respectively. Under Kimi the answer-lookup gate
fires three times and no-real-computation eight times; under GLM only
no-real-computation fires, five times. All 13 no-real-computation gates fall on
GLM-5.4. The largest single gap is doubao-seed-evolving task 28 (Kimi 0 under answer
lookup, GLM 1.000 with an inconclusive chain).

## Protocol and limitations

Each judge produced one valid sample per rollout using FreeHand 0.1.5 with low reasoning
effort, an 18-turn limit and the repository's task rubrics, verdict validation and
Reward. The Python adapter replaced shell execution with a read-only viewer for listing,
reading, literal search and trajectory ranges. It returned verdict JSON directly. No
submitted code was executed. This adaptation differs from the container protocol used
for the published benchmark.

Kimi retried doubao-seed-evolving task 02 after the turn limit and task 29 after an
invalid score; GLM retried doubao-seed-evolving task 28 after malformed JSON. Scores use
the first valid verdict. Single samples do not measure sampling variance. Submitted
files were masked identically for both judges and previous judge outputs were excluded.

## Files and offline verification

- [scores.csv](scores.csv) contains validated scores, gate decisions, success flags and
  counts. The reported three-model comparison uses the 198 rows for doubao-seed-evolving,
  GLM-5.4 and MiniMax-M4.
- [kimi.jsonl](kimi.jsonl) and [glm.jsonl](glm.jsonl) contain one validated verdict per
  line in the corresponding CSV order, with evidence, reasons, trial IDs, SHA-256
  fingerprints and usage for each successful session. Cost figures are FreeHand
  estimates. Public database hostnames and one scientific abbreviation are expanded or
  generalized in the prose. Scores, gates and verdict labels are unchanged.
- Each trial lives under `rollouts/<agent>/<trial>` using the CSV agent name.
  Submission hashes cover a sorted JSON mapping of relative file names to SHA-256 hashes
  of the original checkout bytes. Line endings can vary by checkout. Rubric and prompt
  hashes refer to the files and rendered text used at evaluation time.

## Check the results

With Python 3.11 or newer, run the following from the repository root. The script checks
the comparison table against the detailed scores, validates all verdicts, recomputes
every reward and success flag, checks paired fingerprints, and prints all-run means
without making model calls.

```sh
python3 results/model-comparison/check_results.py
```
