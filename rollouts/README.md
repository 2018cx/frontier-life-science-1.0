# Published rollouts

Every task-run behind the numbers in `results/frontier-doubao-judge-v8.json` and
`results/independent-reeval-24/`, one directory per run:

```
rollouts/doubao/<trial>/     # doubao-seed-evolving, 24 runs
rollouts/step5/<trial>/      # step-5, 23 runs (task 07 was never collected)
```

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

Rebuild with `python3 bench/build_rollouts_bundle.py`.