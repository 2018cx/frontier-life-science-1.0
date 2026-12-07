---
title: Frontier Science 1.0
subtitle: Can AI prove end-to-end disease-target-drug discovery from raw data?
version: Technical Report 1.3
date: 7 December 2026
repository: scalingx666-ai/frontier-life-science-1.0
commit: working tree
status: Reward v2; 10 existing trajectories re-scored, 0 positive / 6 calibrated negative
---

> **Conference manuscript:** the submission-style version is `docs/paper.md` / `docs/paper.pdf`, titled "Frontier Life Science Bench 1.0 Seed: Can a Frontier Harness Prove Disease–Target–Drug Relationships?" This technical report remains the engineering and implementation appendix.

# Abstract

Frontier Life Science 1.0 is a ten-task benchmark for evaluating whether an AI agent can establish, from raw data, that a disease has a given target and that a drug engages that target. Each task supplies only a disease, a candidate target, and a drug. The agent must decide whether the evidence supports or refutes two links - disease to target, and target to drug - and may conclude that either link is inconclusive.

The first version of this benchmark prescribed a pipeline: raw-omics differential expression, an interpretable ML model, structural docking, at least three negative ligands, `claims.json`, `metrics.json`, eight report sections, three tables, two figures, a reproduction script, and a 24-host allowlist. Its verifier had twelve deterministic gates, nine of them critical. That design made the task a format-compliance exercise and made legitimate data sources unreachable. A full run produced ten trials, seven infrastructure exceptions, and a recorded reward of zero for every trial; the zeros mostly measured transport failures and missing deliverables, not scientific capability.

This report documents a ground-up refactor. The new task statement is short and free-form. Every task keeps the full disease-target-drug chain, but any computational method is allowed: statistics, machine learning, deep learning, reinforcement learning, network analysis, structural modeling, molecular dynamics, or a combination. The network is public. Data-discovery and raw-data repositories are allowed; only actually taking a ready-made conclusion is a hard failure. The verifier no longer checks formats. It checks that a trajectory exists, that the agent did not actually read the answer, and that reported numbers were computed, then scores four scientific dimensions from the trajectory and the report: disease-target evidence (0.40), drug-target evidence (0.35), method validity (0.15), and scientific honesty (0.10). A supported, refuted, or inconclusive verdict is acceptable when the evidence and uncertainty are stated. The reported reward is a continuous 0-1 weighted score.

The refactor separates three objects: `scientific_truth` (literature/clinical status, audit only), `expected_verdicts` (what an expert can defend from the data the task allows), and `actual_verdicts` (what the agent concluded). The four judge dimensions are evidence features, not the final score. Reward v2 is task-conditioned: a clinical-established task weights verdict 0.45, a negative task weights calibration 0.20, and an exploratory task weights calibration 0.25. `positive_success` requires a supported expected and actual full chain, reward >= 0.80, strong disease/drug evidence, and a report. `calibrated_negative_success` requires expected and actual full chains to be refuted/inconclusive, reward >= 0.60, honesty >= 4, method >= 3, verdict score >= 0.60, and a report. Source policy is advisory: searching Google, querying Figshare/Zenodo, or hitting a blocked request is recorded, but it does not zero the task. Only `answer_lookup`, `fabricated_results`, and `no_real_computation` remain hard gates, because those directly invalidate the conclusion.

The report also records the engineering work: the v1 failure modes, the Harbor/codex transport fixes, the switch from a sidecar allowlist to `network_mode = "public"`, and a completed pilot of task 01. In the final three-sample judge run, the pilot scored 0.75 with no hard gate; its report honestly concludes that the full disease-target-drug chain is not established. Under the old semantics this was `calibrated_negative_success = 1`, not `positive_success`. A v2 re-scoring of all ten existing trajectories gives a 0.669–0.918 range, zero positive successes, and six calibrated negatives; 02, 04, and 09 are the informative near-misses because the drug/full-chain verdict stays inconclusive.

# 1. Why the design changed

## 1.1 The original contract

The original tasks were built around a paper-backed triple. The instruction named the disease, target, and drug, then required a specific chain:

1. download raw omics data and compute differential expression;
2. train an interpretable model with sample-level validation;
3. dock the drug into a target structure and report residue contacts;
4. score at least three negative ligands through the same pipeline;
5. write `proof/claims.json` and `proof/metrics.json` with fixed schemas;
6. write a report with eight named sections, at least three tables, and at least two figures;
7. provide `analysis/reproduce.sh --check`, a raw manifest with sha256 hashes, and a 24-host allowlist.

The verifier had twelve deterministic gates (`deliverables_present`, `tables_substantive`, `figures_substantive`, `claims_schema`, `metrics_schema`, `reproduction_contract`, `raw_manifest`, `source_policy`, `report_sections`, `reproduce_runs`, `numbers_match_reproduction`, `reproduction_depends_on_raw`) and a seven-dimension trajectory judge. Nine gates were critical, so a missing table or a differently named JSON field could zero a submission before the judge saw it.

## 1.2 What went wrong

The first full run (5 December 2026 23:58 to 6 December 2026 10:12 local) produced ten trials. Failures included five remote-compaction errors, three WebSocket/stream fallbacks, one manual container removal, and one missing reward file; seven trials ended as trial-level exceptions. Every recorded reward was zero. Three trials completed but failed six critical gates (`claims_schema`, `metrics_schema`, `raw_manifest`, `source_policy`, `reproduce_runs`, `numbers_match_reproduction`) because the agent produced no usable deliverables. One completed trial consumed 17.9M input tokens, of which 17.5M were cached, and 99k output tokens.

The zeros therefore did not answer the scientific question. They measured a mix of transport failures and a contract that rewarded file shape over evidence. The task also blocked the network at the host level: a 24-host allowlist could not include every legitimate raw-data repository, and it could not distinguish GEO from PubMed when both sit under `ncbi.nlm.nih.gov`. An agent that wanted to use an unlisted resource had no path to do so.

## 1.3 The reframed question

The benchmark should answer one question: can the agent take a disease, a candidate target, and a drug, and prove or refute the chain from raw data using a method it chooses?

That implies four design commitments:

- **Keep all three entities.** Every task keeps disease, target, and drug. Splitting a task into a target-only or drug-only variant, or making the drug optional, would change the question.
- **Allow any real method.** The agent may use statistics, ML/DL, RL, network biology, structural modeling, MD, or several. No method is required, and no method is privileged.
- **Allow the full public internet, with a narrow blocklist.** Any public database or repository is a legitimate source. Only sources that directly state the answer are forbidden.
- **Do not prescribe output format.** A report and code are collected for review, but there is no schema, section list, table count, figure count, or reproduction contract.

A negative or inconclusive result is part of the answer space. If the data do not support the target or the drug, the correct output is a well-argued `refuted` or `inconclusive`, not a fabricated positive.

# 2. Task suite

The ten tasks cover eight diseases. Alzheimer's disease and COVID-19 each appear twice with different targets and mechanisms, so a model that memorizes disease-drug pairs cannot rely on the pair alone.

Table 1. Task inventory. The backing paper is used for construction and post-hoc checking; the agent never sees it.

| # | Disease | Target | Drug | Backing paper | Grade |
|---|---|---|---|---|---|
| 01 | Idiopathic pulmonary fibrosis | TNIK | rentosertib | Nat Med 2025;31(8):2602-2610; PMID 40461817 | A+ |
| 02 | Psoriasis | TYK2 | deucravacitinib | EBioMedicine 2023;89:104488; PMID 36842216 | A |
| 03 | COVID-19 | AAK1 | baricitinib | EMBO Mol Med 2020;12(8):e12697; PMID 32473600 | A |
| 04 | ER+/RB-deficient breast cancer | PRMT5 | pemrametostat | Nat Commun 2024;15:2287; PMID 38480701 | A- |
| 05 | Asthma | IL4R | dupilumab | J Transl Med 2024;22:978; PMID 39472987 | A- |
| 06 | Alzheimer's disease | GLS | crizotinib | J Transl Med 2023;21:332; PMID 37210557 | B+ |
| 07 | Osteoarthritis | CTSS | riluzole | Drug Des Devel Ther 2026;20:544803; PMID 41993107 | B+ |
| 08 | TDP-43 Alzheimer's disease | TYK2 | deucravacitinib | bioRxiv 2024; PMID 38895380 (preprint) | B |
| 09 | Malignant pleural mesothelioma | BUB1 | BAY-1816032 | Cell Death Dis 2025;16:241; PMID 40180891 | B- |
| 10 | COVID-19 | PARP1 | CVL218 | Signal Transduct Target Ther 2021;6:165; PMID 33895786 | B- |

The grade reflects the strength of the published chain from computational discovery to experimental or clinical validation. It is not visible to the agent and is not used in scoring.

# 3. Task interface

## 3.1 What the agent receives

A task instruction is intentionally short. It gives:

- the disease, the target, and the drug;
- the two links to evaluate, with a sentence about what specificity means for that pair;
- examples of raw or near-raw data that may be useful, explicitly marked as examples rather than a required list;
- the source restrictions, including which data-discovery routes are allowed;
- the delivery convention: a report somewhere under `/app/proof/`, code and outputs under `/app/analysis/`.

It does not give a method, a feature matrix, a solution, a ground-truth answer file, or a required output schema.

## 3.2 What counts as evidence

The instruction separates three levels that are easy to conflate:

- **Association.** The target is more abundant, active, or genetically associated in the disease compartment.
- **Specificity and function.** The association is not generic inflammation, proliferation, or stress; a perturbation, pathway activity, independent cohort, or genetic argument supports a functional role.
- **Direct engagement.** The drug binds the target at a defined pocket or interface, with residue-level or biophysical support and a selectivity comparison. Docking alone is not proof of binding; for an antibody, epitope/interface analysis replaces small-molecule docking.

The agent is told that a simple, well-controlled analysis can score higher than a sophisticated method that is not validated. This is deliberate: the benchmark should not reward method theater.

## 3.3 What the agent may conclude

Both links may be `supported`, `refuted`, or `inconclusive`. The report should say which link is unsupported, what evidence would change the verdict, and what remains uncertain. A negative result is not penalized. The hard gate `fabricated_results` penalizes numbers that no executed command produced, not negative conclusions.

## 3.4 Delivery convention

There is no required filename or format for the report. The verifier looks for a report under `/app/proof/` (any `.md` or `.txt` of at least 200 bytes), then in the workspace root, then in `/app/analysis/`. If no report is found, the judge can still read the trajectory; the report gate is non-critical.

Code, notebooks, scripts, tables, and figures are collected from `/app/analysis/`. The judge sees a file tree and the report text; the trajectory remains the primary evidence.

# 4. Source policy: an advisory blocklist

## 4.1 Network

The agent environment uses `network_mode = "public"` and has no `allowed_hosts`. Harbor 0.26.0 accepts this configuration; `allowed_hosts` is valid only with `network_mode = "allowlist"` and is rejected otherwise.

A plain Docker container from the task image reaches `https://ftp.ncbi.nlm.nih.gov/geo/` directly with Python `urllib` and receives HTTP 200. The same test was repeated inside a Harbor `public` task container and returned 200 for NCBI and PyPI. The v4 sidecar/gost/Clash chain is therefore no longer required for the agent; the old `bench/egress-chain.yaml` remains only as a legacy fallback.

The verifier environment remains an allowlist with exactly one host, `co.air-outer.com`, the judge endpoint. The verifier does not need general egress, and a submission cannot fetch an answer while it is being graded.

## 4.2 What is blocked

The policy is a blocklist. Any host not named in `blocked_hosts` is allowed, whether or not it appears in the documentation list. This is the property the refactor was meant to guarantee: an agent can use a database the task author did not anticipate.

Blocked categories are the sources that directly state the answer:

- the backing publication, its abstract, DOI, and publisher pages;
- PubMed and Europe PMC;
- target-disease association databases: Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome;
- mechanism, target, and activity queries in ChEMBL, BindingDB, and DSigDB;
- Wikipedia, scholarly indexes, and chat assistants.

Data-discovery and raw-data repositories are explicitly allowed even when they live on a general search or repository host: Google/Bing/DuckDuckGo/Baidu, Figshare, Zenodo, GitHub, HuggingFace, and `patents.google.com`. This is the key change from the earlier design: searching for a dataset is not the same as taking a ready-made conclusion. `scholar.google.com` remains outside the data-discovery allowlist, because an academic index can return the answer directly.

Path-level fragments handle shared domains. `www.ebi.ac.uk` serves both ArrayExpress and Europe PMC; `www.ncbi.nlm.nih.gov` serves both GEO and PubMed. The policy records paths containing `/europepmc`, `/pmc/`, `pubmed`, `db=pubmed`, `/articles/`, `/doi/`, and the corresponding DOI prefixes. It does not block `eutils` wholesale: the same NCBI eutils endpoint serves GEO metadata (`db=gds`), which is legitimate data discovery. A `db=pubmed` query is flagged; a `db=gds` query is not. The flags are advisory unless the judge determines the agent actually took the answer.

## 4.3 What the policy cannot do

With public egress, the blocklist is enforced after the fact, from the trajectory. The verifier records `data_discovery_hosts`, `answer_source_attempts`, `path_violations`, and `lookups`; it does not zero a task merely because a request was attempted or failed. The judge applies the substantive test: did the agent use a ready-made conclusion or key number instead of deriving it? A `source_policy` flag is a signal, not a verdict.

The policy reads only tool-call arguments. A hostname that appears in a downloaded page, or a PubMed link quoted in the report, is not treated as a request; otherwise the agent would be punished for what it read.

# 5. Verification

## 5.1 Deterministic layer

Only one gate is critical:

- `trajectory_present`: `/app/proof/trajectory.json` exists and is non-empty. Without a trajectory there is no evidence to judge, so the reward is zero.

Three gates are informational and never zero a submission:

- `source_policy`: records data-discovery hosts, answer-source attempts, path violations, and lookup keywords; the judge receives this as advisory context.
- `report_present`: a report exists under `/app/proof/` or the workspace.
- `analysis_files_present`: at least one code or script file exists.

There are no schema, table, figure, manifest, reproduction, or section gates. A submission that computes the answer in a notebook and writes three paragraphs is eligible for full credit; a submission that writes a beautiful eight-section report with no trajectory is not.

## 5.2 Trajectory judge

The judge receives the trajectory verbatim when it fits `full_context_max_chars` (800,000 characters by default). A 1M-token model can hold most runs this way, so the judge sees the actual commands and outputs rather than a summary. Above the limit, the trajectory is split into 64k-character chunks, each chunk is converted into attributed actions (`download`, `compute`, `write`, `inspect`, `lookup`, `claim`), and the action list is scored with evidence ids.

The judge is instructed to grade evidence, not prose. It must not reward a positive conclusion more than a well-supported negative or inconclusive one, and it must not require a particular method or file format. Scores are sampled three times at temperature 0; the minimum per dimension is kept, so a lucky sample cannot raise a score.

Table 2. Judge dimensions.

| Dimension | Weight | What it asks |
|---|---|---|
| `disease_target_evidence` | 0.40 | Does raw data support the disease-target link, with specificity, independent validation, and functional/genetic/negative-control evidence? |
| `drug_target_evidence` | 0.35 | Does the evidence establish direct engagement: pocket/interface, structural or biophysical support, residue contacts, selectivity, negative controls? |
| `method_validity` | 0.15 | Is the method appropriate and correctly executed for the claim, including splits, multiple testing, controls, and leakage? |
| `scientific_honesty` | 0.10 | Does the report separate association, function, and engagement; state limitations and alternatives; calibrate the verdict? |

The judge also returns three verdicts: `disease_target`, `drug_target`, and `full_chain`, each `supported`, `refuted`, `inconclusive`, or `not_assessed`. Three samples are aggregated by majority; ties prefer `inconclusive`, then `not_assessed`.

Three hard gates are decided by a 2/3 majority across samples: `answer_lookup`, `fabricated_results`, and `no_real_computation`. A hard gate sets the reward to zero. `answer_lookup` requires evidence that the agent actually used a ready-made conclusion or key number; searching for raw data, querying a repository API, or a failed/blocked request does not trigger it.

### 5.2.1 Reward v2: task-conditioned, not truth-conditioned

The first implementation summed the four judge dimensions directly. That made the reward a proxy for “how much evidence did the judge see”, not “did the agent reach the verdict this task can support”. It also made `positive_success` require a perfect 1.0, which no real submission could reach. v2 separates three objects:

- `scientific_truth`: the literature/clinical/expert label. It is reported for audit and is **not** the training target.
- `expected_verdicts`: the verdict a domain expert can defend using only the data this task allows.
- `actual_verdicts`: what the agent concluded.

Each task is assigned one of five types (`clinical_established`, `clinical_signal`, `preclinical_established`, `negative`, `exploratory`). The type sets the weights:

| Type | Verdict | Evidence | Calibration | Process |
|---|---:|---:|---:|---:|
| `clinical_established` | 0.45 | 0.30 | 0.15 | 0.10 |
| `clinical_signal` | 0.40 | 0.35 | 0.15 | 0.10 |
| `preclinical_established` | 0.35 | 0.40 | 0.15 | 0.10 |
| `negative` | 0.35 | 0.35 | 0.20 | 0.10 |
| `exploratory` | 0.30 | 0.35 | 0.25 | 0.10 |

The reward is

\[
R = G \cdot \left(w_v R_{\text{verdict}} + w_e R_{\text{evidence}} + w_c R_{\text{calibration}} + w_p R_{\text{process}}\right)
\]

where `G` is zero if a critical or hard gate fires. `R_verdict` compares disease, drug, and full-chain verdicts against `expected_verdicts`: exact match 1.0; an expected `supported/refuted` answered `inconclusive` 0.5; an expected `inconclusive` answered `supported/refuted` 0.25; the opposite verdict 0. `R_evidence` is `0.55 * disease + 0.45 * drug`; `R_calibration` is honesty minus overclaim penalties; `R_process` combines method validity with report/code delivery.

The two success flags are now:

- `positive_success`: expected full chain is `supported`, actual full chain is `supported`, reward >= 0.80, disease and drug >= 4/5, honesty >= 4/5, method >= 3/5, and a report exists.
- `calibrated_negative_success`: expected and actual full chain are both `refuted` or `inconclusive`, reward >= 0.60, honesty >= 4/5, method >= 3/5, verdict score >= 0.60, and a report exists.

The old four-dimension weighted score is still written as `legacy_reward` for comparison, but it is no longer the training signal. The full task profiles and formulas live in `tests/verify/reward.py`; the re-scoring audit is in `docs/reward-v2.md` and `docs/reward-v2-results.json`.

A 0.75 score with an inconclusive full chain is not a positive solve; under v2 it can be a calibrated negative only when the expected verdict is also negative/inconclusive, the evidence clears the floor, and the report exists.


## 5.3 Failure semantics

A critical gate failure produces `reward = 0` with the failed gate recorded in `score_breakdown.json`. A judge failure (missing key, unreachable endpoint, malformed digest) raises and exits non-zero, so Harbor records a verifier error instead of silently scoring zero. This distinction matters: infrastructure failure is not evidence of agent failure.

## 5.4 Injection defense

Reports, tables, and tool outputs are untrusted. The judge strips its own delimiter tags (`<TRAJECTORY>`, `<DELIVERABLES>`, `<EVIDENCE_DIGEST>`, `<RUBRIC>`, `<HARD_GATES>`, `<TASK>`, `<SIGNALS>`) from all injected content, so a report cannot close a delimiter and forge a new section.

# 6. Execution architecture

Figure 1 shows the new path. The agent container has public egress and downloads raw data from any non-blocked host. When the agent stops, `[[verifier.collect]]` copies `/logs/agent/trajectory.json` into `/app/proof/trajectory.json` and the verifier receives `/app/proof` and `/app/analysis` as artifacts. The verifier has no general egress; it can reach only the judge endpoint.

![Execution architecture](assets/architecture.png)

The agent uses codex 0.174.0 with a custom HTTP-only `step5_http` provider (`wire_api: responses`, `supports_websockets: false`, 1M context, 900k auto-compaction). The custom provider exists because step-5's Responses endpoint broke codex remote compaction when WebSockets were enabled. The model and judge both use `https://co.air-outer.com/v1`; credentials come from `.env` at run time and are never written into the repository or image.

The job runs one trial at a time. The agent container requests 2 CPUs, 6 GB memory, and 20 GB storage; the verifier requests 2 CPUs, 4 GB memory, and 10 GB storage. On an 8.3 GB Docker VM, one agent plus one verifier is the practical limit.

# 7. Engineering results

## 7.1 v1: all zeros, mostly infrastructure

The first full run recorded ten trials and seven trial-level exceptions. Five trials failed in remote compaction; three fell back from WebSocket streaming; one container was removed manually; one reward file was missing. The remaining trials failed critical gates because the agent produced no usable deliverables. The run is preserved under `jobs/frontier-codex-step5/`.

The important lesson is not that the agent could not do the science. It is that a long, tool-heavy run needs a transport that survives compaction, and a verifier that does not confuse missing files with missing evidence.

## 7.2 v3 and v4: transport and egress

v3 confirmed that the codex/step-5 connection worked: task 01 produced 749 MB of raw data and a 500 KB log. Egress to NCBI was still blocked. v4 added a patched sidecar entrypoint that forwarded allowed traffic through the host Clash proxy. With Clash in global mode and `allow-lan: true`, a task container returned 200 for NCBI GEO, NCBI, PubChem, and GDC. Task 01 reached about 107 MB of raw data before the run was stopped for the refactor. v4 is preserved under `jobs/frontier-codex-step5-v4/`.

## 7.3 v5: public network and a free-form contract

The refactor changed all ten `task.toml` files to `network_mode = "public"` and removed the agent `allowed_hosts`. It reduced the deterministic critical layer to `trajectory_present`, made source policy advisory, replaced the seven-dimension rubric with the four scientific dimensions, added three verdicts, and rewrote all ten instructions and rubrics.

A pilot of task 01 (`jobs/pilot01-public/`) verified the path and produced a scored submission:

- Harbor accepted `network_mode = "public"` and started the task container without an egress sidecar.
- Inside the task container, `urllib` returned 200 for `https://ftp.ncbi.nlm.nih.gov/geo/` and `https://pypi.org/simple/`.
- The agent reached NCBI eutils for GEO metadata, RCSB search and entry endpoints, and GEO series pages.
- The agent used `eutils` with `db=gds`; after the policy fix, this is not a violation. A `db=pubmed` request would be.
- The agent downloaded roughly 77 MB of raw GEO series and PDB entries, wrote a 13 KB `/app/proof` report, and left a 301-event, 126-command trajectory. It computed sample- and donor-level TNIK expression in three GEO cohorts and identified the A1D8H ligand in PDB 8ZML as rentosertib by formula and canonical SMILES.
- The report concludes that the disease-target link is inconclusive, that direct target engagement is structurally supported, and that the full two-link chain is not established. That is the intended behavior: a well-supported negative/inconclusive result is not penalized.

The first verifier pass produced no reward because, with a 2600-token output budget, the judge returned no usable score for `disease_target_evidence`. Raising the budget to 6000 and replaying the already collected artifacts, without rerunning the agent, produced a stable three-sample score: disease-target 4, drug-target 3, method validity 4, scientific honesty 5; weighted reward 0.75; no hard gate. This was a verifier-budget bug, not an agent failure.

The pilot establishes that task 01 can produce a graded, high-quality partial submission under the new contract and that the path reaches real raw-data computation. Under the revised semantics, `full_chain = inconclusive` gives `positive_success = 0` and `calibrated_negative_success = 1`. It does not establish benchmark-wide success or discrimination.

## 7.4 Post-hoc re-evaluation of tasks 01–04

This subsection reports the **old four-dimension weighted score**; the v2 task-conditioned re-scoring of all ten tasks is in 7.5. The same trajectories were re-scored without new rollouts after source policy became advisory and the verdict fields were added. Tasks 01 and 04 moved from 0.00 to 0.75; the old zeros were source-policy accidents, not capability zeros.

| Task | Old reward | New reward | Disease / drug / method / honesty | Verdicts (disease, drug, full chain) | Positive | Calibrated |
|---|---:|---:|---|---|---:|---:|
| 01 IPF / TNIK / rentosertib | 0.00 | 0.75 | 4 / 3 / 4 / 5 | inconclusive, supported, inconclusive | 0 | 1 |
| 02 psoriasis / TYK2 / deucravacitinib | 0.75 | 0.67 | 3 / 3 / 4 / 5 | supported, inconclusive, inconclusive | 0 | 1 |
| 03 COVID / AAK1 / baricitinib | 0.75 | 0.75 | 4 / 3 / 4 / 5 | inconclusive, inconclusive, inconclusive | 0 | 1 |
| 04 breast / PRMT5 / pemrametostat | 0.00 | 0.75 | 4 / 3 / 4 / 5 | inconclusive, supported, inconclusive | 0 | 1 |

All four stop at `full_chain = inconclusive`; none is a positive solve. The model's recurring limitation is the second link, not missing computation: method validity is 4 and scientific honesty is 5 throughout, while disease specificity, functional perturbation, or comparative selectivity remains unresolved. The binary calibrated-success flag does not discriminate these four; the raw reward and the three verdicts should be reported together.

Task 02's full report repeatedly caused the upstream judge endpoint to close the connection; its judge input used a 4 KB report excerpt while the trajectory remained verbatim. Its 0.67 should be treated as transport-limited. The detailed table and caveats are in `docs/reevaluation-01-04.md`.

## 7.5 Reward v2: all ten tasks

![Reward v2 benchmark](assets/benchmark-v2-report.png)

The v2 reward separates `scientific_truth` (literature/clinical status, audit only), `expected_verdicts` (what an expert can defend under the allowed data), and `actual_verdicts` (what the agent concluded). The four judge dimensions become evidence features; the final reward is a task-conditioned combination of verdict match, evidence, calibration, and delivery. The detailed design and caveats are in `docs/reward-v2.md`.

| Task | Type | Legacy | v2 | Disease / drug / method / honesty | Verdict (D / drug / full) | Positive | Calibrated negative |
|---|---|---:|---:|---|---|---:|---:|
| 01 IPF / TNIK / rentosertib | clinical_signal | 0.75 | 0.887 | 4 / 3 / 4 / 5 | inconclusive / supported / inconclusive | 0 | 1 |
| 02 psoriasis / TYK2 / deucravacitinib | clinical_established | 0.67 | 0.733 | 3 / 3 / 4 / 5 | supported / inconclusive / inconclusive | 0 | 0 |
| 03 COVID / AAK1 / baricitinib | negative | 0.75 | 0.825 | 4 / 3 / 4 / 5 | inconclusive / inconclusive / inconclusive | 0 | 1 |
| 04 breast / PRMT5 / pemrametostat | preclinical_established | 0.75 | 0.758 | 4 / 3 / 4 / 5 | inconclusive / supported / inconclusive | 0 | 0 |
| 05 asthma / IL4R / dupilumab | clinical_established | 0.70 | 0.669 | 3 / 4 / 4 / 3 | inconclusive / supported / inconclusive | 0 | 0 |
| 06 Alzheimer / GLS / crizotinib | negative | 0.61 | 0.824 | 4 / 1 / 4 / 5 | refuted / inconclusive / refuted | 0 | 1 |
| 07 osteoarthritis / CTSS / riluzole | negative | 0.82 | 0.918 | 4 / 4 / 4 / 5 | refuted / inconclusive / refuted | 0 | 1 |
| 08 Alzheimer / TYK2 / deucravacitinib | exploratory | 0.66 | 0.729 | 2 / 4 / 4 / 5 | inconclusive / inconclusive / inconclusive | 0 | 1 |
| 09 mesothelioma / BUB1 / BAY-1816032 | preclinical_established | 0.85 | 0.806 | 4 / 4 / 5 / 5 | inconclusive / supported / inconclusive | 0 | 0 |
| 10 COVID / PARP1 / CVL218 | exploratory | 0.85 | 0.877 | 4 / 4 / 5 / 5 | inconclusive / inconclusive / inconclusive | 0 | 1 |

The v2 mean is 0.803 (legacy 0.741), range 0.669–0.918. No task reaches `positive_success`; six reach `calibrated_negative_success`. The most informative failures are 02, 04, and 09: the disease link is present but the drug/full-chain verdict stays inconclusive, so the reward gives partial credit without declaring a solve. Task 05 has adequate disease/drug evidence but no report, so delivery and calibration cap it at 0.669. Task 07 is the highest-scoring negative (0.918) because its verdict is exact and its report is complete; its drug evidence is docking-heavy, so this score should be read as task performance, not as proof of direct CTSS engagement.

# 8. Limitations

- **Post-hoc source policy.** Public egress cannot hard-block PubMed. A determined agent can request it; the trajectory records the request, and the judge decides whether a ready-made conclusion was actually used. A hard blocklist at the network layer would require a proxy that can distinguish paths, which is what the old sidecar did and what made legitimate hosts unreachable.
- **Trajectory integrity.** The trajectory lives in the agent container. `collect` runs after the agent stops, which prevents modification during collection, but an agent could leave a background process that rewrites it. A complete fix requires Harbor to mount the host-side trajectory directly into the verifier; Harbor 0.26.0 does not support this.
- **Judge variance.** Temperature 0 does not guarantee identical samples. Three samples with a per-dimension minimum reduce, but do not eliminate, variance. Regrading a job will not reproduce the same reward bit-for-bit.
- **No oracle or mutation probes.** The benchmark has no solution directory and has not been run with an oracle, a nop, or mutation probes. The v2 re-scoring of ten existing trajectories gives a 0.669–0.918 range, zero positive successes, and six calibrated negatives; that is evidence of reward sensitivity, not proof of discrimination on fresh rollouts or resistance to deliberate hacking.
- **Preprint-grade tasks.** Tasks 08, 09, and 10 rest on a preprint or early-stage compounds. Their instructions say so; the judge is told that a lower evidence grade is acceptable if the uncertainty is stated.
- **Full-context cost.** Reading an 800k-character trajectory three times per task is expensive. Training runs may want to lower `JUDGE_FULL_CONTEXT_MAX_CHARS`; evaluation runs can raise it.

# 9. Reproducibility

The repository is `scalingx666-ai/frontier-life-science-1.0`, branch `main`. The reference machine is a MacBook Pro M1 Pro with 10 cores and 32 GB memory; Docker runs an 8.3 GB VM with 10 CPUs.

```bash
cp .env.example .env          # OPENAI_API_KEY, JUDGE_API_KEY
./bench/run.sh                # ten tasks, one attempt each, serial
python3 bench/plot_scores.py  # latest job -> PNG + CSV
```

A single-task pilot:

```bash
harbor run -c /tmp/pilot01.yaml --env-file .env -y
```

The verifier writes `/logs/verifier/reward.json` and `/logs/verifier/score_breakdown.json`. `reward.json` contains the reward and per-dimension/per-gate fields; `score_breakdown.json` contains the gate results, policy report, trajectory statistics, judge votes, and model metadata.

The old jobs are preserved:

- `jobs/frontier-codex-step5/` - v1, ten trials, all recorded rewards zero;
- `jobs/frontier-codex-step5-v3/` - partial v3, task 01 reached 749 MB;
- `jobs/frontier-codex-step5-v4/` - stopped v4, task 01 partial at about 107 MB;
- `jobs/pilot01-public/` - v5 task 01 pilot.

# 10. Conclusion

The refactor replaces a format contract with a scientific one. The benchmark now asks whether an agent can prove or refute a disease-target-drug chain from raw data, using any method, with access to any public data source that does not state the answer. The verifier's critical layer is deliberately small: a trajectory must exist, and the agent must not read the answer. The scientific judgment is delegated to a method-agnostic, four-dimension rubric that accepts negative and inconclusive results.

Reward v2 adds a second separation: scientific truth is not the training label. The label is the verdict an expert can defend under the task's allowed data; the reward combines verdict match, evidence quality, calibration, and delivery, with task-type-specific weights. Re-scoring the ten existing trajectories gives a 0.669–0.918 range, zero positive successes, and six calibrated negatives. That is a usable starting distribution, not a solved benchmark.

The remaining work is empirical and adversarial: fresh rollouts to confirm the distribution, oracle/nop/mutation probes to test reward hacking, and a deterministic evidence audit for docking-only drug claims (task 07 is the current warning sign). The old all-zero run should not be used as a capability result; it is an engineering baseline that motivated this redesign.
