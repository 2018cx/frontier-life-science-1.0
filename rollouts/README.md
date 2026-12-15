# Published rollouts

Every task-run behind the numbers in `results/frontier-doubao-judge-v8.json`
(the 24 published tasks), `results/independent-reeval-24/`, and
`results/frontier-doubao-judge-v8-25-33.json` (the 9 dev0.1 extension tasks),
one directory per run:

```
rollouts/doubao/<trial>/     # doubao-seed-evolving, 33 runs (24 published + 9 extension)
rollouts/step5/<trial>/      # step-5, 23 runs (task 07 was never collected)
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
`python3 bench/build_extension_rollouts_bundle.py`.