# Ceiling-free re-evaluation (branch `ceiling-free`)

## What changed

- `reward.py` no longer reads or applies per-task `disease_target_ceiling_level` /
  `drug_target_ceiling_level`. Link scores are used raw.
- The FreeHand judge prompt no longer receives an evidence ceiling and no longer
  says "apply the two evidence ceilings separately".
- The 24 rubrics no longer store ceiling fields or ceiling sentences in their
  briefs.
- `positive_success` now requires one link at 4/5 or better and both links at
  3/5 or better. A low ceiling can no longer make a 3/5 link count as "strong".
- `reward_version` is `v7`; `scoring_mode` is `ceiling_free`.

## Score-only re-score of saved verdicts

No judge re-run; applies the new reward to the stored dimension scores.

| Run | n | Old mean | New mean | Old outcomes (S/P/O/N) | New outcomes |
|---|---:|---:|---:|---|---|
| step-5 canonical 23 | 23 | 0.747 | 0.750 | 1/14/7/1 | 1/13/7/2 |
| doubao-seed-evolving partial | 11 | 0.7045 | 0.7109 | 0/7/1/3 | 0/7/1/3 |

Only two tasks move:

- **11 CF**: 0.762 → 0.832 (the old target–drug ceiling clipped 4/5 to 3/5).
- **18 migraine**: partial → neither. Both links were 3/5; the old low ceiling
  let a 3/5 link satisfy the "strong link" test, which is exactly the false
  partial the ceiling created.

## Re-judged subset with the ceiling-free prompt

One FreeHand sample unless noted.

| Task | Old reward | New reward | New link scores | Full-chain verdict |
|---|---:|---:|---|---|
| 06 Alzheimer / GLS / crizotinib | 0.612 | 0.542 | 3 / 1 | inconclusive |
| 11 CF / CFTR F312del / ivacaftor | 0.762 | 0.912 | 5 / 4 | inconclusive |
| 13 CML / BCR-ABL1 / imatinib, 1 sample | 0.832 | 0.902 | 4 / 5 | inconclusive |
| 13 CML / BCR-ABL1 / imatinib, 3 samples | 0.832 | 0.752 | 3 / 4 | inconclusive (3/3) |

The 3-sample re-judgment of 13 is the important result: **all three samples
returned `full_chain = inconclusive`**, so 13 is no longer strict. The published
`1/23` strict result came from a single judge sample that returned `supported`.
Removing the ceiling did not create that instability, but it exposes it.

## Interpretation

- Ceiling removal is not a large mean-reward change on the existing scores:
  0.747 → 0.750. The old ceilings were doing little numerical work except on 11.
- The larger problem is judge variance. A single FreeHand sample can flip the
  only strict task. Any paper claim about strict full-chain closure needs
  multi-sample judging, not one sample.
- The old `positive_success` definition also inflated task 18 because its low
  ceiling made 3/5 count as strong. The new rule removes that artifact.

## Not done yet

- A full 3-sample re-judgment of all 23 step-5 and 11 doubao trajectories.
- Paper/README rewrite and figure regeneration.
- Decision on whether the strict denominator should exclude tasks whose evidence
  is intentionally open (06/07).

## Final sweep (v8): all 47 verdicts re-judged, one judge

The tables above are the interim score-only re-score and are superseded. The released
numbers re-judge every stored submission with FreeHand + `doubao-seed-evolving`
(low effort, one sample, 40-minute timeout) under Reward v7.

| Run | n | Mean | Median | Outcomes (strict / partial / open / neither) |
|---|---:|---:|---:|---|
| step-5 | 23 | 0.790 | 0.820 | 0 / 17 / 5 / 1 |
| doubao | 24 | 0.817 | 0.832 | 2 / 20 / 1 / 1 |
| doubao, task 20 excluded | 23 | 0.848 | — | — |

- Paired over 23 common tasks: +0.041 (doubao 16 wins, 2 losses, 5 ties).
- Doubao closures: 13 (CML / BCR-ABL1 / imatinib) and 15 (EGFR NSCLC / EGFR /
  osimertinib). No step-5 closure.
- 05 and 13 tie at 0.982 with identical 5/5/4/5 profiles; only 13 is supported.
  11 scores 1.000 and does not close; 15 closes at 0.832.
- Task 20 (doubao) lost its analysis tree during artifact collection and is scored
  0.098 from the report alone; it is a collection failure, not a model result.

The 13 instability documented above is confirmed: the earlier 1/23 came from one
step-5 judge sample, and the same artifacts are `inconclusive` under the v8 judge.
Any strict count near zero must be reported with its judge and its sample count.
