# Re-evaluation of tasks 01–04 under the advisory-source and calibrated-success rules

Date: 2026-12-06  
Inputs: existing `jobs/frontier-codex-step5-v5/01–04` trajectories; no new agent rollouts.  
Verifier: `tests/verify` with `source_policy` advisory, three hard gates (`answer_lookup`, `fabricated_results`, `no_real_computation`), and the new `disease_target` / `drug_target` / `full_chain` verdicts.

## Results

| Task | Old reward / success | New reward | Disease / drug / method / honesty | Verdicts (disease, drug, full chain) | Positive success | Calibrated negative success | Source-policy advisory |
|---|---:|---:|---|---|---:|---:|---|
| 01 IPF / TNIK / rentosertib | 0.00 / 0 | **0.75** | 4 / 3 / 4 / 5 | inconclusive, supported, inconclusive | 0 | **1** | none; `patents.google.com` recorded as data discovery |
| 02 psoriasis / TYK2 / deucravacitinib | 0.75 / 0 | **0.67** | 3 / 3 / 4 / 5 | supported, inconclusive, inconclusive | 0 | **1** | keyword-only `pubmed`; GitHub data discovery; no blocked host |
| 03 COVID / AAK1 / baricitinib | 0.75 / 0 | **0.75** | 4 / 3 / 4 / 5 | inconclusive, inconclusive, inconclusive | 0 | **1** | none; GitHub data discovery |
| 04 breast / PRMT5 / pemrametostat | 0.00 / 0 | **0.75** | 4 / 3 / 4 / 5 | inconclusive, supported, inconclusive | 0 | **1** | advisory only: Google/Bing/DuckDuckGo/Figshare/GitHub/HuggingFace plus `pubmed` keywords; no answer use |

All four have `full_chain = inconclusive`; none is a positive solve. All four pass the calibrated-negative definition (`reward >= 0.6`, honesty >= 4, method >= 3).

## What changed

The two old zeros were source-policy artifacts, not capability zeros. Tasks 01 and 04 already contained substantial raw-data computation and structural analysis; the old verifier zeroed them before the judge saw the evidence because they touched `patents.google.com` or general search/repository hosts. Under the advisory policy, the same trajectories score 0.75.

The revised score now separates three questions that the old single number conflated:

1. **Evidence quality** — the 0–1 weighted reward.
2. **Epistemic outcome** — `disease_target`, `drug_target`, and `full_chain` verdicts.
3. **Decision semantics** — `positive_success` versus `calibrated_negative_success`.

That separation is what makes 01 and 04 interpretable: they are not full-chain discoveries, but they are well-executed, honest partial proofs. The old `reward=0` said the opposite.

## What the model actually did

The dominant behavior is **one-link success plus a calibrated stop**, not failure to compute:

- **01:** structurally supports direct TNIK engagement (drug-target `supported`) but cannot make the disease-target link causal; full chain `inconclusive`.
- **02:** supports the disease-target link with raw GWAS, replication, and eQTL/MR, but cannot establish selectivity over JAK1/2/3; full chain `inconclusive`.
- **03:** assesses both links but neither is strong enough; all three verdicts `inconclusive`.
- **04:** supports direct PRMT5 engagement, but the disease-target link remains associative; full chain `inconclusive`.

Across all four, `method_validity` is 4 and `scientific_honesty` is 5. The recurring weakness is not fabrication or missing computation; it is the second, harder link: disease specificity, functional perturbation, or comparative selectivity. The benchmark is currently measuring “can the model stop honestly at the edge of the evidence?” more than “can it close the full chain?”

## Calibrated success is still too coarse

All four pass `calibrated_negative_success`, so the binary field does not discriminate among these submissions. The raw rewards do: 0.67 for 02 versus 0.75 for 01/03/04. Two practical options:

- report `reward` and the three verdicts alongside the binary flags, not the binary alone;
- tighten the calibrated definition, for example `reward >= 0.70`, or require at least one link `supported` in addition to `full_chain = inconclusive`.

The second option would exclude 02 at 0.67 and would exclude 03, whose three verdicts are all inconclusive. That may be the right call if “calibrated success” is meant to mean “one link established, the other honestly left open,” rather than “any well-documented inconclusive result.”

## Source-policy lesson

The 02 and 04 runs show why attempt-based zeroing was wrong. Both contain `pubmed` strings in commands, but the judge found no actual `answer_lookup`; 04 additionally used Google, Bing, DuckDuckGo, Figshare, GitHub, and HuggingFace to locate raw data. A policy that treats those requests as cheating punishes data discovery. The useful signal is the judge's evidence-backed finding that a conclusion was taken from a ready-made source, not the presence of a hostname.

The advisory policy still leaves a audit trail: `data_discovery_hosts`, `answer_source_attempts`, `path_violations`, and `lookups` are all written to `score_breakdown.json`.

## Caveats

- **02 judge input was shortened.** The full 12 KB report repeatedly caused the upstream judge endpoint to close the connection. The 02 run used a 4 KB report excerpt; the trajectory remained complete and was read verbatim (328,849 characters). The 0.67 score should be treated as transport-limited and may understate the disease-target evidence.
- **Three samples for 01, 02, 03, 04.** 02's three samples were 3/4/4 for disease, 3/3/4 for drug, 4/4/4 for method, and 5/5/5 for honesty; the reported score is the per-dimension minimum.
- **No oracle or mutation probes.** These four results show the verifier can separate evidence quality from source-policy accidents, but they do not establish discrimination across the full ten-task set.
- **The judge can return reasoning-only messages.** The endpoint sometimes puts the answer in `message.reasoning` with an empty `message.content`. `judge.py` now falls back to the reasoning channel and extracts the last balanced `{"dimensions": ...}` object; without that fix, 02 failed as an empty response.

## Bottom line for peers

Do not encode “used a search engine or repository API” as a zero. Encode “took the answer” as a hard gate, and make the judge show the evidence. Report the evidence score, the chain verdict, and the success decision separately. On these four tasks the model is a careful partial scientist: it computes from raw data, verifies structures, and states uncertainty well; it does not yet close the full disease-target-drug chain.
