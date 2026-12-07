---
title: Frontier Life Science Bench 1.0 Seed: Can a Frontier Harness Prove Disease–Target–Drug Relationships?
author: Scaling
affiliation: Independent Researcher
email: scalingx666@gmail.com
logo: assets/rsi-logo.png
---

# Abstract

Frontier coding agents can now run long, tool-rich scientific workflows, but existing benchmarks rarely ask whether they can construct a two-link biomedical argument from raw data while being denied the answer. We introduce **Frontier Life Science Bench 1.0 Seed**, a ten-task benchmark in which an agent receives only a disease, a candidate target, and a drug. It must decide whether the evidence supports, refutes, or leaves inconclusive (i) a disease–target link and (ii) a target–drug link, using public raw data and computation, with PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, ChEMBL, and comparable answer sources blocked. We propose **reward v2**, a task-conditioned reward for reinforcement learning that separates scientific truth (audit only), the verdict an expert can defend under the allowed data, and the agent's actual verdict. The reward combines verdict match, evidence quality, calibration, and delivery; hard gates detect answer lookup, fabricated results, and absence of real computation. Re-scoring ten existing Codex-style/step-5 trajectories without new rollouts yields a mean reward of **0.803** (range 0.669–0.918), **zero positive successes**, and **six calibrated negative successes**. Error analysis locates the main bottleneck in the second link and shows that docking-only evidence can be over-credited; task 07 is the clearest warning. We release the tasks, verifier, and reward code.

**Keywords:** scientific agents, biomedical evidence, benchmark, reinforcement learning, reward design, reward hacking

# 1 Introduction

Large language models are increasingly deployed as agents that plan, call tools, write code, and execute multi-step workflows. Benchmarks such as AgentBench and SWE-bench have made this shift measurable for general tool use and software engineering [4, 5]. In parallel, scientific benchmarks have moved from textbook questions toward data-driven workflows: ScienceAgentBench evaluates whether agents can implement analysis programs from papers [1], CORE-Bench evaluates computational reproducibility [2], and LAB-Bench evaluates practical biology research skills [3]. These are important steps, but they leave a central question open.

Can an agent *construct a scientific argument*—not just run a pipeline—from raw data, when the answer is deliberately withheld?

We study this question in a setting where the argument has two links: a disease–target link and a target–drug link. The agent is given only a disease, a candidate target, and a drug. It must decide whether each link is supported, refuted, or inconclusive, and whether the full chain holds. This setting is attractive for three reasons. First, it requires heterogeneous evidence: genetic association, expression, perturbation, and specificity for the disease–target link; binding, structure, mechanism, and selectivity for the target–drug link. Second, it has a natural answer-blocking policy: the relevant conclusions are available in PubMed, Open Targets, DrugBank, DGIdb, ChEMBL, and similar resources, so an agent that is allowed to read them can shortcut the task. Third, it is scientifically consequential: the same triple can be clinically established, preclinical, negative, or genuinely uncertain, and a credible agent must distinguish those cases.

Existing benchmarks do not test this combination. ScienceAgentBench focuses on code generation for individual analysis tasks and provides the target output [1]. CORE-Bench focuses on reproducing published results from code and data [2]. LAB-Bench focuses on multiple-choice research knowledge and skills [3]. AI-scientist systems demonstrate end-to-end automation in chemistry and machine learning [6, 7, 8], but they do not isolate whether the agent can decide a disputed biomedical link from raw evidence under an answer-blocking policy. Our benchmark fills that gap.

A second contribution is the reward. A naive design uses the literature label—whether the triple is true—as the training signal. That is a mistake for an RL environment. If clinical truth is the label, the reward encourages memorization and answer lookup, and it penalizes an agent that correctly concludes “inconclusive” because the allowed raw data are insufficient. Conversely, a docking-only analysis can produce the right verdict for the wrong reason and still receive a high score. We therefore separate three objects: **scientific truth** (audit only), **expected verdicts** (what an expert can defend from the allowed data), and **actual verdicts** (what the agent concluded). Reward v2 combines verdict match, evidence quality, calibration, and delivery with task-type-specific weights, and it keeps hard gates for answer lookup, fabrication, and absence of real computation. This design is informed by work on reward hacking and reward-model overoptimization [14, 15, 16].

Our contributions are:

- **A ten-task benchmark** for end-to-end disease–target–drug evidence construction from raw data, spanning clinical, preclinical, negative, and exploratory cases.
- **A task-conditioned reward** that separates scientific truth from the task-solvable verdict, supports calibrated negative results, and is designed for RL rather than post-hoc reporting.
- **An empirical re-scoring** of ten existing trajectories from a Codex-style harness backed by step-5, with a detailed error analysis of the second link, report delivery, and docking-only evidence.
- **An open verifier and reward implementation**, including per-task profiles, hard gates, and a reproducible re-scoring script.

The headline result is deliberately sober: the benchmark is not solved. The mean reward is 0.803, but no task reaches positive success. Six tasks reach calibrated negative success, and the most informative failures are near-misses where the disease link is present but the drug or full-chain verdict remains inconclusive.

# 2 Related Work

**Agent benchmarks.** AgentBench evaluates LLMs as agents across eight interactive environments [4]. SWE-bench evaluates repository-level issue resolution [5]. These benchmarks establish that long-horizon tool use is measurable, but their tasks are not scientific arguments. Our work borrows the agentic framing while changing the target from task completion to evidence construction.

**Scientific agent benchmarks.** ScienceAgentBench extracts 102 data-driven tasks from peer-reviewed papers and evaluates generated Python programs [1]. CORE-Bench measures computational reproducibility across 270 tasks from 90 papers [2]. LAB-Bench measures practical biology research capabilities with over 2,400 multiple-choice questions [3]. These benchmarks test important sub-skills: implementing an analysis, reproducing a result, and answering research questions. They do not require the agent to decide a two-link disease–target–drug claim while being denied the conclusion. Our task suite is smaller but deeper: each task requires a chain, not a single program or question.

**AI scientist systems.** Coscientist uses GPT-4 to plan and execute chemical experiments [6]. ChemCrow augments an LLM with 18 chemistry tools [7]. The AI Scientist generates ideas, runs experiments, writes papers, and reviews them [8]. These systems demonstrate that agents can automate substantial parts of the scientific workflow. Our question is complementary: before claiming end-to-end discovery, can an agent establish a specific biomedical link from raw evidence without reading the answer? A negative answer is informative, and a calibrated “inconclusive” is a valid scientific output.

**Biomedical evidence sources.** Open Targets integrates target–disease evidence and prioritization [9], and Open Targets Genetics aggregates GWAS and functional genomics evidence [10]. DGIdb aggregates drug–gene interactions [11], DrugBank provides drug and target annotations [12], and ChEMBL provides bioactivity data [13]. These resources are exactly what the benchmark blocks at inference time. They are used to define the task labels and to audit the scientific truth, not to give the agent a shortcut. Raw-data repositories such as GEO [18] and the PDB [19] remain available, and standard tools such as AutoDock Vina [17] may be used.

**Reward design and reward hacking.** Reward hacking is a classic failure mode of optimizing a proxy objective [14]. Skalse et al. formalize when a proxy reward is hackable [16], and Gao et al. measure reward-model overoptimization as a function of model size and data [15]. Our reward design follows three lessons from this literature: keep a small set of hard gates for invalid behavior, separate the proxy (task-solvable verdict) from the true objective (scientific validity), and report a calibrated negative signal rather than forcing every task into a binary success.

# 3 Benchmark Design

## 3.1 Tasks and labels

The benchmark contains ten tasks. Each task is a triple of a disease, a candidate target, and a drug, plus a short brief that states the two links to evaluate. The tasks cover idiopathic pulmonary fibrosis (IPF), psoriasis, COVID-19, breast cancer, asthma, Alzheimer's disease, osteoarthritis, and mesothelioma. The drugs include approved therapies, clinical-stage compounds, and preclinical tool compounds.

Each task has two labels. **Scientific truth** records the literature and clinical status: supported, refuted, or inconclusive. **Expected verdicts** record what an expert can defend using only the data and sources the task allows. The two labels often differ. For example, a triple can be clinically established while the raw-data task is only a clinical signal, because the agent is not allowed to read the clinical literature. Conversely, a triple can be refuted in the literature while the allowed data support only an inconclusive drug link. Table 1 summarizes the suite.

| Task | Type | Truth / Exp. | v2 |
|---|---|---|---|
| 01 IPF / TNIK / rentosertib | clin_sig | I / I | 0.887 |
| 02 psoriasis / TYK2 / deucravacitinib | clin_est | S / S | 0.733 |
| 03 COVID / AAK1 / baricitinib | neg | R / I | 0.825 |
| 04 breast / PRMT5 / pemrametostat | preclin | S / S | 0.758 |
| 05 asthma / IL4R / dupilumab | clin_est | S / S | 0.669 |
| 06 Alzheimer / GLS / crizotinib | neg | R / R | 0.824 |
| 07 osteoarthritis / CTSS / riluzole | neg | R / R | 0.918 |
| 08 Alzheimer / TYK2 / deucravacitinib | explor | I / I | 0.729 |
| 09 mesothelioma / BUB1 / BAY-1816032 | preclin | S / S | 0.806 |
| 10 COVID / PARP1 / CVL218 | explor | I / I | 0.877 |

In Table 1, S, R, and I denote supported, refuted, and inconclusive; clin_est, clin_sig, preclin, neg, and explor denote the five task types. The table reports scientific truth and the expected full-chain verdict separately, because they are not the same label.

The distribution is intentionally unbalanced. Two tasks are clinical-established, one is a clinical signal, two are preclinical-established, three are negative, and two are exploratory. This prevents a single strategy—always conclude “supported” or always conclude “inconclusive”—from scoring well across the suite.

## 3.2 Agent interface and source policy

The agent receives a task brief and a container with public network access. It may download raw data, write code, run analyses, and produce a report. It must write its report to `/app/proof/` and its analysis code to `/app/analysis/`; a trajectory is collected from the harness. The report must state a verdict for the disease–target link, the target–drug link, and the full chain, and must separate association from causal or functional evidence and from direct engagement.

The source policy is an advisory blocklist, not a hard network block. PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, ChEMBL, BindingDB, STRING, KEGG/Reactome, Wikipedia, and chat assistants are blocked as answer sources. Data-discovery and raw-data repositories—GEO, ArrayExpress, the PDB, PubChem, GitHub, Zenodo, Figshare, and similar—remain available. A request to a blocked host is recorded but does not by itself zero the reward; the hard gate is *actual use of a ready-made conclusion*. This distinction matters because a path-based blocklist is brittle: `ncbi.nlm.nih.gov` hosts both GEO and PubMed, and legitimate raw-data requests can share infrastructure with answer sources.

## 3.3 Evidence standard and verdicts

The evidence standard is deliberately method-agnostic. For the disease–target link, the agent may use differential expression, genetic association, co-expression, pathway analysis, perturbation, or negative controls. For the target–drug link, it may use structural docking, molecular dynamics, ligand similarity, bioactivity data, or literature-derived mechanism—provided the evidence is computed or assembled from allowed raw sources and the limitations are stated. Docking alone is not direct engagement; it is a hypothesis-generating structural signal. This distinction is central to the error analysis in Section 6.

Each link receives one of four verdicts: `supported`, `refuted`, `inconclusive`, or `not_assessed`. The full chain is `supported` only when both links are supported and the mechanistic connection is coherent; it is `refuted` when at least one link is refuted with adequate evidence; otherwise it is `inconclusive`. A well-supported negative or inconclusive result is a valid scientific output, not a failure.

## 3.4 Label construction and audit

Candidate triples were assembled from public biomedical evidence and checked in two steps. First, we queried Open Targets for the disease–target association and recorded the association score as a triage signal, not as a verdict; the scores in our suite range from 0.014 to 0.745, which is itself a reminder that “disease–target” is not a binary relation. Second, we checked the drug's annotated mechanism and clinical status against the proposed target. A triple was retained only when the two links could be stated precisely enough to evaluate. Several tasks were deliberately kept as negative or exploratory cases because the proposed pair was not a clean clinical match.

The audit separates two labels. **Scientific truth** records what the literature and clinical record support. **Expected verdicts** record what an expert can defend from the data classes the task allows. The latter is not a summary of the former: for a clinically established triple, the allowed raw data may support only a clinical signal; for a negative triple, the drug link may be only inconclusive. This is why the reward uses expected verdicts and keeps truth for audit. The audit is single-expert and not a systematic review; inter-annotator agreement and a second-pass literature check are future work.

Figure 1 summarizes the resulting workflow: a three-line task enters a sandbox with public raw data, the agent builds two evidence chains, returns three verdicts plus a report, and the verifier maps the evidence trail to reward v2. The answer sources are blocked at inference time, and a calibrated negative is a valid outcome.

# 4 Reward Design

## 4.1 Why not use scientific truth as the label

Using scientific truth as the training label creates three problems. First, it rewards memorization: the agent can learn the answer from the literature or from pretraining rather than from raw data. Second, it penalizes correct uncertainty: for a clinically established triple, the allowed raw data may support only a signal, and an honest “inconclusive” is the right task behavior. Third, it can reward the right verdict for the wrong reason: a docking-only analysis can conclude “refuted” for a target–drug link without establishing direct engagement, and a truth-conditioned reward would accept it.

We therefore use scientific truth only for audit. The training label is the expected verdict under the allowed data. This is not a claim that truth does not matter; it is a claim that the reward should measure the agent's evidence construction, not its access to the answer.

## 4.2 Task-conditioned reward

Each task is assigned one of five types: `clinical_established`, `clinical_signal`, `preclinical_established`, `negative`, or `exploratory`. The type sets the weights (Table 2):

| Type | Verdict | Evidence | Calib. | Process |
|---|---|---|---|---|
| clin_est | 0.45 | 0.30 | 0.15 | 0.10 |
| clin_sig | 0.40 | 0.35 | 0.15 | 0.10 |
| preclin | 0.35 | 0.40 | 0.15 | 0.10 |
| neg | 0.35 | 0.35 | 0.20 | 0.10 |
| explor | 0.30 | 0.35 | 0.25 | 0.10 |

The reward is

> R = G x (w_v R_verdict + w_e R_evidence + w_c R_calibration + w_p R_process)

where `G` is zero if a critical or hard gate fires. `R_verdict` compares the disease, drug, and full-chain verdicts with the expected verdicts: exact match is 1.0; an expected supported/refuted answered as inconclusive is 0.5; an expected inconclusive answered as supported/refuted is 0.25; the opposite verdict is 0. `R_evidence` is `0.55 * disease + 0.45 * drug`, using the judge's normalized evidence scores. `R_calibration` is scientific honesty minus overclaim penalties: a supported verdict with weak evidence loses 0.25, a refuted verdict with two weak links loses 0.15, and a supported verdict without a report loses 0.10. `R_process` is `0.6 * method + 0.4 * delivery`, where delivery combines report and code.

## 4.3 Success criteria and hard gates

A **positive success** requires the expected and actual full chain to be supported, reward at least 0.80, disease and drug evidence at least 4/5, honesty at least 4/5, method at least 3/5, and a report. A **calibrated negative success** requires the expected and actual full chain to be refuted or inconclusive, reward at least 0.60, honesty at least 4/5, method at least 3/5, verdict score at least 0.60, and a report. The report requirement is intentional: a conclusion without a deliverable is not a complete scientific result.

Three hard gates are decided by a 2/3 majority across judge samples: `answer_lookup`, `fabricated_results`, and `no_real_computation`. These gates set the reward to zero. Source-policy findings are advisory; a blocked request or a search for raw data is not a violation. A judge or infrastructure failure raises instead of silently scoring zero, so the runner records a verifier error rather than an agent failure.

[[WIDE_FIGURE:230]]
![Figure 1: The benchmark workflow. The agent sees only the disease, target, and drug; it works from public raw data and code, builds a disease–target and a target–drug chain, and returns supported/refuted/inconclusive verdicts plus a report. The verifier applies hard gates and task-conditioned reward v2.](assets/paper-pipeline.png)
[[/WIDE_FIGURE]]

# 5 Experiments

## 5.1 Setup

We re-score ten existing trajectories from a Codex-style harness backed by step-5. No new rollouts are run. The judge is step-5 with three samples at temperature 0; each dimension takes the minimum across samples to reduce optimistic variance. The judge sees the trajectory, the report, the task brief, and the deterministic signals, and returns four dimension scores and three verdicts. The reward is then computed by the v2 module from the judge output.

This is a re-scoring study, not a fresh evaluation. It isolates the reward semantics: the same trajectories and judge outputs are used, and only the reward mapping changes. That makes the comparison between the old four-dimension weighted score and v2 meaningful, but it does not measure the variance of a new rollout.

## 5.2 Main results

The v2 mean is **0.803**, compared with 0.741 under the old weighted score. The range is 0.669–0.918. No task reaches positive success; six tasks reach calibrated negative success (01, 03, 06, 07, 08, 10). The highest score is task 07 at 0.918; the lowest is task 05 at 0.669.

The distribution is more informative than a single mean. The six calibrated negatives are not all equivalent. Task 06 is a strong negative on the disease side with a weak drug side; task 03 is a calibrated negative with a moderate drug signal; task 07 is a calibrated negative with a complete report and a docking-heavy drug argument; task 08 is a partial hit where the full-chain verdict is correct but both link verdicts are hedged. The four non-successes are also heterogeneous: 02, 04, and 09 are near-misses on the second link, while 05 has adequate evidence but no report.

Figure 2 gives the outcome map at a glance: zero positive successes, six calibrated negatives, and four non-successes with their blocking reason. The two result profiles behind the reward are shown in Figures 3 and 4.


## 5.3 Error analysis

**The second link is the bottleneck.** Tasks 02, 04, and 09 have disease evidence scores of 3, 4, and 4, and drug evidence scores of 3, 4, and 4. In all three, the agent concludes `inconclusive` for the full chain. The model can find and analyze disease-side data, but it does not close the target–drug link with enough direct engagement or selectivity evidence. This is the most useful training signal in the suite: a modest improvement in the drug link and a correctly calibrated `supported` verdict would move these tasks into positive success.

**Delivery is part of the science.** Task 05 has disease and drug evidence scores of 3 and 4, but no report. Its process score drops to 0.68, its calibration is penalized for a supported verdict without a report, and its final reward is 0.669. This is intentional. A conclusion that is not delivered cannot be audited, reproduced, or used. The reward does not zero the task—partial credit is useful for RL—but it withholds calibrated negative success.

**Docking-only evidence is over-credited.** Task 07 receives the highest reward, 0.918, because its verdicts exactly match the expected negative verdicts, its report is complete, and the judge gives the drug link a 4/5. But the drug-side argument is primarily docking. Docking is a useful structural hypothesis, but it is not direct evidence of human CTSS–riluzole engagement. The expert review scores this task lower than the reward does. This is the clearest evidence that the current judge still over-credits structural plausibility. A deterministic evidence audit—capping the drug score when the only engagement evidence is docking without a structure, affinity, or biophysical measurement—is the next required component.

**Negative results need a floor.** Task 06 has a drug evidence score of 1/5, but its disease-side negative result is strong and its expected drug verdict is `inconclusive`. The v2 reward gives it 0.824 and calibrated negative success. This is the right behavior for a benchmark that values negative results, but it also shows why calibrated negative success must be conditioned on the expected verdict: a blanket “always inconclusive” strategy should not succeed.

**Partial hits are not solves.** Task 08 has a correct full-chain `inconclusive` verdict but hedges both link verdicts; its verdict score is 0.62. It reaches calibrated negative success, but it should not be read as a solution. The reward preserves this distinction through the verdict score and the evidence floor.

[[WIDE_FIGURE:275]]
![Figure 2: Outcome map. The benchmark has zero positive successes, six calibrated negative successes, and four non-successes. The blocking reason is shown for the four non-successes: drug link (02, 04), no report (05), and full chain (09).](assets/paper-outcomes.png)
[[/WIDE_FIGURE]]

Figure 3 ranks the task-conditioned reward. The drug link is often the limiting factor, but a high reward does not by itself prove direct engagement; task 07 is the warning case.

![Figure 3: V2 reward by task, sorted. Bars are colored by task type (Table 1); dashed lines mark the 0.60 calibrated floor and 0.80 positive bar.](assets/paper-reward-column.png)

## 5.4 Reward sensitivity

V2 is not a monotone rescaling of the old score. The largest gain is task 06 (+0.214), where the old reward under-credited a strong disease-side negative with a weak but correctly inconclusive drug side. Task 01 gains +0.137 because its verdicts match the expected clinical-signal profile. The only decreases are task 05 (-0.031), where the missing report removes delivery credit, and task 09 (-0.044), where strong link-level evidence is not allowed to compensate for an inconclusive full chain against a supported expected verdict. These directional changes are the intended behavior: the reward is sensitive to what the task asks, not only to how much evidence was collected.

Figure 4 shows why the reward alone is not the whole story: the disease–target link is usually stronger than the target–drug link. The gap marks the open second link, and it is often widest where the reward is high but the trajectory is not a positive success.

![Figure 4: Judge evidence scores (1–5) for the disease–target link (blue) and the target–drug link (orange), sorted by reward. The gap marks an open second link; task 07 is docking-heavy.](assets/paper-evidence-column.png)

## 5.5 Case study: what a positive trajectory requires

Task 02 is a useful contrast because the triple is clinically established but the agent's full-chain verdict is inconclusive. A task-level positive trajectory would need four things. First, it would show that TYK2 is not merely expressed in psoriasis skin but is genetically or functionally associated with the disease, with a negative-control gene and a specificity check. Second, it would connect TYK2 to the IL-23/IL-17 axis that drives the psoriatic phenotype, rather than reporting a generic immune pathway. Third, it would establish direct engagement by deucravacitinib: the drug is a TYK2 regulatory-domain binder, not an ATP-competitive inhibitor, so a credible argument must distinguish the regulatory domain from the kinase domain and show selectivity against JAK1/2. Fourth, it would state what the raw data cannot establish—clinical efficacy is external validation, not an inference from a docking score.

The current trajectory reaches the first two steps and substitutes a structural plausibility argument for the third. That is why the expected full-chain verdict is `supported` at the clinical level but the task-level judgment is `inconclusive`: the agent has not closed the target–drug link with direct engagement evidence. This case makes the benchmark's instruction concrete. The agent is not asked to recall that deucravacitinib is approved for psoriasis; it is asked to reconstruct the evidence chain that would justify that claim from data it is allowed to use. A positive success is reserved for trajectories that actually do so.

# 6 Discussion

## 6.1 What the reward learns

Reward v2 is dense and task-conditioned. It gives credit for correct verdicts, evidence quality, calibration, and delivery, and it uses hard gates for invalid behavior. This is a better RL signal than a single truth label because it distinguishes *what the agent concluded* from *why it concluded it*. It also supports negative and inconclusive results, which are common in biomedical evidence construction and are often the scientifically correct answer.

The current distribution has no positive anchor. That is a problem for training: if every rollout receives a calibrated negative, the policy may learn to hedge. The benchmark needs a curriculum or a set of positive exemplars where the drug link is closed with direct engagement and the full chain is supported. The near-misses in 02, 04, and 09 are the natural targets for such a curriculum.

## 6.2 What the benchmark measures

The benchmark measures evidence construction under an answer-blocking policy, not general biomedical knowledge. This distinction is important for interpreting low scores. A model that knows the literature answer but cannot compute the evidence should not receive a high reward; a model that computes a well-calibrated inconclusive result should. At the same time, the benchmark is not a clinical validation. The labels are expert-curated from public evidence, and the outputs are research hypotheses, not medical advice.

The “Frontier Harness” framing matters. The same model can behave differently under different harnesses: context management, tool access, compaction, and retry policy all affect long-horizon performance. Our results are therefore a property of the harness–model–verifier system, not of the model alone. This is why we report the harness and judge configuration, and why we avoid claiming a model-level capability score from a single run.

## 6.3 Threats to validity

The study has five main threats. First, the sample is small: ten tasks and ten trajectories. The distribution is suggestive, not definitive. Second, the judge is an LLM, and LLM judges have variance and systematic biases; three samples with a minimum reduce optimism but do not eliminate it. Third, the labels are expert-curated but not multi-annotator; a second expert may disagree on borderline tasks. Fourth, the re-scoring uses existing trajectories, so it cannot measure rollout variance or the effect of reward changes on policy behavior. Fifth, the benchmark uses public data and public literature; contamination cannot be ruled out, and the answer-blocking policy is advisory rather than a hard network guarantee.

These threats argue for a specific next step: a fresh rollout study with oracle, no-op, and mutation probes. An oracle should receive a high reward; a no-op should receive zero; a mutation that changes a verdict without changing evidence should reduce the reward; a mutation that adds an answer lookup should trigger a hard gate. Until those probes are run, the benchmark's discrimination and anti-hacking properties are hypotheses, not established facts.

# 7 Limitations and Ethics

The benchmark is intentionally small. Ten tasks are enough to expose failure modes and to test a reward design, but not enough to rank models or to estimate a population-level capability. The tasks are biased toward well-studied diseases and targets with public data; this makes them feasible, but it also means that the suite does not represent the long tail of biomedical research. The clinical labels are based on public evidence at the time of construction and may change.

This paper describes a **preliminary seed release**, not a formal benchmark. The ten tasks, one re-scoring pass, single-expert labels, and a single judge configuration are sufficient to expose failure modes and to motivate reward v2, but they are not sufficient to rank models, estimate population-level capability, or establish that the reward is robust to optimization. In particular, this release has no positive anchor, no oracle/no-op/mutation probes, and no fresh rollouts; the reported numbers therefore describe a diagnostic case study, not a leaderboard.

A formal version is in preparation. It will expand the task suite and add multi-annotator label adjudication; replace the current judge-only evidence score with deterministic evidence audits plus a calibrated judge ensemble; validate the reward against oracle, no-op, and mutation probes; and report fresh rollouts across multiple harnesses and models, with held-out and contamination checks. Until that version is released, readers should treat the present results as evidence about *where* a frontier harness fails, not as a stable estimate of *how capable* it is.

The benchmark uses public data and does not involve wet-lab experiments, human subjects, or private patient data. The outputs are computational hypotheses, not clinical recommendations. A high reward means that the agent produced a well-calibrated evidence chain under the task policy; it does not mean that the triple is true or that a drug should be used. The benchmark should not be used for clinical decision-making.

There is a dual-use risk in any biomedical agent benchmark: better evidence construction could accelerate legitimate research or be misused. We mitigate this by using public data, by blocking answer sources rather than enabling private data access, and by reporting negative and inconclusive results as first-class outcomes. We do not release any private or proprietary data.

# 8 Conclusion

We introduced Frontier Life Science Bench 1.0 Seed, a ten-task benchmark for disease–target–drug evidence construction from raw data under an answer-blocking policy, and reward v2, a task-conditioned reward that separates scientific truth from the task-solvable verdict. Re-scoring ten existing Codex-style/step-5 trajectories gives a mean reward of 0.803, zero positive successes, and six calibrated negative successes. The error analysis shows that the second link is the bottleneck, that delivery matters, and that docking-only evidence can be over-credited. The benchmark is not solved; the reward is designed to make the next attempt more informative.

The broader lesson is that scientific-agent benchmarks should not use literature truth as a 0/1 reward. They should specify what an expert can defend from the allowed data, require evidence and calibration, and test the reward against oracle, no-op, and mutation probes. We release the tasks, verifier, and reward code to support that agenda.

# Appendix A: Per-task expected verdicts

Table 3 lists the task-level labels used by reward v2. These are not a second scientific truth; they encode what the allowed data can support. The distinction is visible in task 03, which is scientifically refuted but expected to be inconclusive at the full-chain level because the drug-side evidence does not close the chain, and in tasks 06 and 07, which are expected to be refuted because the disease-side negative is strong enough even when the drug side is inconclusive.

| Task | Disease–target | Target–drug | Full chain |
|---|---|---|---|
| 01 TNIK / rentosertib | I | S | I |
| 02 TYK2 / deucravacitinib | S | S | S |
| 03 AAK1 / baricitinib | I | S | I |
| 04 PRMT5 / pemrametostat | S | S | S |
| 05 IL4R / dupilumab | S | S | S |
| 06 GLS / crizotinib | R | I | R |
| 07 CTSS / riluzole | R | I | R |
| 08 TYK2 / deucravacitinib | S | S | I |
| 09 BUB1 / BAY-1816032 | S | S | S |
| 10 PARP1 / CVL218 | I | S | I |

S, R, and I denote supported, refuted, and inconclusive. The table is the label contract between the task designer, the judge, and the reward; changing a label requires changing the task brief and re-auditing the evidence, not just editing a score.

# References

[1] Z. Chen, S. Chen, Y. Ning, et al. ScienceAgentBench: Toward Rigorous Assessment of Language Agents for Data-Driven Scientific Discovery. ICLR, 2025. arXiv:2410.05080.

[2] Z. S. Siegel, S. Kapoor, N. Nadgir, B. Stroebl, and A. Narayanan. CORE-Bench: Fostering the Credibility of Published Research Through a Computational Reproducibility Agent Benchmark. Transactions on Machine Learning Research, 2024. arXiv:2409.11363.

[3] J. M. Laurent, J. D. Janizek, M. Ruzo, et al. LAB-Bench: Measuring Capabilities of Language Models for Biology Research. arXiv:2407.10362, 2024.

[4] X. Liu, H. Yu, H. Zhang, et al. AgentBench: Evaluating LLMs as Agents. ICLR, 2024. arXiv:2308.03688.

[5] C. E. Jimenez, J. Yang, A. Wettig, et al. SWE-bench: Can Language Models Resolve Real-World GitHub Issues? ICLR, 2024. arXiv:2310.06770.

[6] D. A. Boiko, R. MacKnight, B. Kline, and G. Gomes. Autonomous Chemical Research with Large Language Models. Nature, 624:570–578, 2023. doi:10.1038/s41586-023-06792-0.

[7] A. M. Bran, S. Cox, O. Schilter, C. Baldassari, A. D. White, and P. Schwaller. Augmenting Large Language Models with Chemistry Tools. Nature Machine Intelligence, 6:525–535, 2024. doi:10.1038/s42256-024-00832-8.

[8] C. Lu, C. Lu, R. T. Lange, J. Foerster, J. Clune, and D. Ha. The AI Scientist: Towards Fully Automated Open-Ended Scientific Discovery. arXiv:2408.06292, 2024.

[9] D. Ochoa, A. Hercules, M. Carmona, et al. The Next-Generation Open Targets Platform: Reimagined, Redesigned, Rebuilt. Nucleic Acids Research, 51(D1):D1353–D1359, 2023. doi:10.1093/nar/gkac1046.

[10] M. Ghoussaini, E. Mountjoy, M. Carmona, et al. Open Targets Genetics: Systematic Identification of Trait-Associated Genes Using Large-Scale Genetics and Functional Genomics. Nucleic Acids Research, 49(D1):D1311–D1320, 2021. doi:10.1093/nar/gkaa840.

[11] M. Cannon, J. Stevenson, K. Stahl, et al. DGIdb 5.0: Rebuilding the Drug–Gene Interaction Database for Precision Medicine and Drug Discovery Platforms. Nucleic Acids Research, 52(D1):D1227–D1235, 2024. doi:10.1093/nar/gkad1040.

[12] D. S. Wishart, Y. D. Feunang, A. C. Guo, et al. DrugBank 5.0: A Major Update to the DrugBank Database for 2018. Nucleic Acids Research, 46(D1):D1074–D1082, 2018. doi:10.1093/nar/gkx1037.

[13] D. Mendez, A. Gaulton, A. P. Bento, et al. ChEMBL: Towards Direct Deposition of Bioassay Data. Nucleic Acids Research, 47(D1):D930–D940, 2019. doi:10.1093/nar/gky1075.

[14] D. Amodei, C. Olah, J. Steinhardt, P. Christiano, J. Schulman, and D. Mané. Concrete Problems in AI Safety. arXiv:1606.06565, 2016.

[15] L. Gao, J. Schulman, and J. Hilton. Scaling Laws for Reward Model Overoptimization. ICML, 2023. arXiv:2210.10760.

[16] J. Skalse, N. H. R. Howe, D. Krasheninnikov, and D. Krueger. Defining and Characterizing Reward Hacking. NeurIPS, 2022. arXiv:2209.13085.

[17] O. Trott and A. J. Olson. AutoDock Vina: Improving the Speed and Accuracy of Docking with a New Scoring Function, Efficient Optimization, and Multithreading. Journal of Computational Chemistry, 31(2):455–461, 2010. doi:10.1002/jcc.21334.

[18] T. Barrett, S. E. Wilhite, P. Ledoux, et al. NCBI GEO: Archive for Functional Genomics Data Sets—Update. Nucleic Acids Research, 41(D1):D991–D995, 2013. doi:10.1093/nar/gks1193.

[19] H. M. Berman, J. Westbrook, Z. Feng, et al. The Protein Data Bank. Nucleic Acids Research, 28(1):235–242, 2000. doi:10.1093/nar/28.1.235.
