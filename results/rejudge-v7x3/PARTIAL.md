# v7x3 re-judgment: partial status

Stopped at **19/34 trials** because the StepFun `StepThesis` budget pool
returned HTTP 402 (`used 5002.2 / 5000 CNY`). No further FreeHand calls can run
until the pool is increased or a different StepFun key is supplied.

## Completed

- step5: 15/23
- doubao: 4/11
- step5 mean (completed only): 0.7385
- doubao mean (completed only): 0.7430
- step5 full-chain supported: 0 / 15
- doubao full-chain supported: 0 / 4

On the completed step5 subset, every full-chain verdict is `inconclusive`,
including 13 (`reward 0.890`, link scores 4/5 and 5/5). The old single-sample
strict result for 13 does not replicate under three samples.

## Missing

step5: 02, 08, 19, 20, 21, 22, 23, 24
doubao: 03, 06, 07, 08, 09, 11, 12

## Next

Increase the StepThesis budget or provide a key whose pool has headroom, then run:

```bash
set -a; source ~/.config/harbor/doubao.env; set +a
python3 bench/rejudge_all_v7x3.py --workers 6 --samples 3
```

The script is resumable and skips the 19 completed trials.
