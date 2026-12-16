# Published rollouts

Published and contributed rollouts, one directory per run. The judged runs
back the numbers in `results/frontier-doubao-judge-v8.json` (the 24 published
tasks), `results/independent-reeval-24/`, and
`results/frontier-doubao-judge-v8-25-33.json` (the 9 dev0.1 extension tasks).
The bundle also contains 66 contributed GLM-5.4 and MiniMax-M4 runs whose
offline judge scores are still pending (`reward: null` in `INDEX.json`).

```
rollouts/doubao/<trial>/     # doubao-seed-evolving, 33 runs (24 published + 9 extension)
rollouts/step5/<trial>/      # step-5, 23 runs (task 07 was never collected)
rollouts/glm-5.4/<trial>/    # GLM-5.4, 33 contributed runs, unjudged
rollouts/minimax-m4/<trial>/ # MiniMax-M4, 33 contributed runs, unjudged
```

The 9 extension runs (tasks 25-33) were judged with the same doubao-seed-evolving
FreeHand model and ceiling-free Reward v7 contract as the published 24, but served
from the Ark endpoint because the co.air-outer.com gateway stopped offering that
model for this account; their INDEX rows carry an `extension` marker.

Each directory holds

| file | what it is |
|---|---|
| `trajectory.json` | the model's full step log: reasoning, every shell command, real stdout/stderr |
| `report.md` | the report the model submitted |
| `code/` | the analysis scripts it wrote under `/app/analysis`, paths preserved |
| `result.json` | optional sanitized Harbor run metadata for contributed/unjudged runs (tokens, timing, exceptions; internal endpoints and paths stripped) |

`INDEX.json` maps every run to its trial id, reward, the four dimension scores,
the full-chain verdict, and where the trajectory came from.

## What is deliberately not here

The downloaded raw data — 62 GB under `jobs/`, up to 768 MB per trial in FinnGen
and GWAS summaries. The trajectory shows each download command, so the inputs
are reproducible but are not shipped.

## Known gaps and edits

- **20-gerd-atp4a-omeprazole (doubao)**: the run's own `trajectory.json` was
  never collected (only `codex.txt` and `report.md` survived). The trajectory
  here was rebuilt from the codex log by `bench/codex_to_atif.py`; `code_files`
  is 0 because the analysis tree is missing, which is why the run scores 0.098
  and why it should be excluded from model comparisons.
- **07-osteoarthritis-ctss-riluzole**: one 130 MB `miniforge.sh` installer the
  agent downloaded is excluded by the 2 MB per-file limit.
- **Vendored dependencies** (`env/`, `site-packages/`, `lightdock_src/`, …) are
  excluded; only the agent's own scripts are copied.
- **`AKIA…` access-key ids** inside presigned S3 URLs from public data mirrors
  are replaced with `AKIA_REDACTED` (3 occurrences). They belong to DepMap/CTRP
  public buckets, not to this project.

- **Extension tasks 25-33 (doubao)**: vendored trees the agents unpacked
  (an `mmenv` Python environment, HMMER sources under `hmmer-3.4`/`hmmer_arm`)
  are excluded on top of the standard VENDOR set, so only the agents' own scripts
  count against the 3 MB per-trial code cap.

Rebuild the published 24+23 bundle with `python3 bench/build_rollouts_bundle.py`;
append the 9 extension rollouts without touching the published ones with
`python3 bench/build_extension_rollouts_bundle.py`. These builders regenerate
only the judged Doubao/step-5 rows; they do not recreate the contributed runs.
In particular, `build_rollouts_bundle.py` rewrites `INDEX.json` from its 47
source rows, so preserve or re-merge the extension and contributed rows after
running it.

## Contributed runs (`glm-5.4` & `minimax-m4`)

- `rollouts/glm-5.4/<trial>/`: **33 runs** on `dev0.1` (`GLM-5.4`, `reasoning_effort=medium`, Codex CLI). Tasks `10` and `33` hit the 7200s agent timeout (`report.md` absent, trajectories and scripts preserved); Task `26` ran inline without separate `.py` files under `/app/analysis`.
- `rollouts/minimax-m4/<trial>/`: **33 runs** on `dev0.1` (`MiniMax-M4`, `reasoning_effort=medium`, Codex CLI). All 33 runs produced `report.md`, analysis scripts under `code/`, and full `trajectory.json` logs (Task `08` finished with `ApiRateLimitError` recorded after writing its 25 KB report).
- Each contributed directory includes `trajectory.json`, `report.md` (when produced), `code/`, and a sanitized Harbor `result.json` (token counts, timing, and exception metadata; internal endpoints and local paths stripped). Offline judge scoring (`reward` / `dims`) has not been run yet (`reward: null` in `INDEX.json`).