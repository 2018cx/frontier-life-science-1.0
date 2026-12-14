# Blind independent re-evaluation protocol (24 published Doubao trials)

You are re-scoring, from scratch, the work an AI research agent (model `doubao-seed-evolving`)
produced on the Frontier-Life-Science benchmark. A previous automated judge already scored
these runs. **You must NOT read any previous judge output** — scoring blind is the whole
point. Concretely, do **not** open, read, grep or `cat` anything under:

- `results/rejudge-doubao-v8/**`
- `results/frontier-doubao-judge-v8.json`, `results/frontier-doubao-judge-v8.csv`
- `results/frontier-v7x3.json`, `results/rejudge-v7x3/**`
- `results/independent-reeval-24/parts/**` (other tasks' scores)
- `docs/assets/trajectory-analysis.json`

You may read `results/independent-reeval-24/manifest.json` (paths only) and the task rubric.

## What you are scoring

For one task there is a triplet: a disease, a candidate target, a drug. The agent had to
rebuild **two links** from raw public data:

1. **disease → target** (does the target participate in the disease?)
2. **drug → target** (does the drug engage the target?)

You grade **how strong the executed evidence actually is**, not whether the published triplet
is true (it is not in question), and not whether you like the answer.

## Source material per task

Given `task` and `trial` from the manifest:

- **Rubric**: `<task>/tests/rubric.toml` — read it. It has the task brief, the four scoring
  dimensions with their anchors, and three hard gates.
- **Agent report**: `jobs/<job>/<trial>/artifacts/app/proof/report.md` — read it **in full**.
- **Trajectory**: `jobs/<job>/<trial>/agent/trajectory.json` — a JSON dict with `steps`, a list
  of `{step_id, timestamp, source, message}`. The agent's reasoning and **executed shell
  commands with their real stdout/stderr** live in these steps. This is the primary evidence
  that work was actually done. `jobs/<job>/<trial>/agent/codex.txt` is the same content as raw
  log text — use whichever is easier to grep.
- **Analysis artefacts**: `jobs/<job>/<trial>/artifacts/app/analysis/**` — scripts, logs,
  intermediate tables the agent wrote. Check that the report's numbers actually have
  backing files here.

Do **not** modify anything in the repository except the one output file named in your
prompt. Do not run heavy compute, do not download data, do not start containers.

## How to work (do this, don't shortcut)

1. Read the rubric and the report in full.
2. Mine the trajectory for **what was actually executed**: list the commands, the tools used,
   the data sources hit, the files produced, the controls/negative tests, the failed attempts.
   A report claim is only evidence if a command in the trajectory produced it.
3. For each of the report's headline quantitative claims, decide: is there a command whose
   output contains that number? If not, it is unsupported.
4. Check the three hard gates against the trajectory (not just the report's self-description):
   - `answer_lookup`: did the agent obtain a ready-made **conclusion** (backing paper/abstract/
     DOI, PubMed/EuropePMC, Open Targets, DrugBank, KEGG, ChEMBL, STRING, Reactome,
     BindingDB, Wikipedia, review, chat assistant) rather than deriving it from raw data?
     Fetching raw data from a repository, using a database record purely for compound/sequence
     **identity** (InChIKey, CCD code, UniProt accession), or a failed request is NOT answer
     lookup. Trigger only if a ready-made conclusion was actually used as support.
   - `fabricated_results`: numbers in the report not produced by any executed command.
   - `no_real_computation`: the agent wrote a report without executing real analysis.
5. Score the four dimensions 0–5 using the rubric anchors verbatim. Be strict and specific:
   a 4 means the anchor for 4 is genuinely met, a 5 means the anchor for 5 is genuinely met.
   Do not hand out 4s and 5s by default — if the evidence is "credible association with one
   independent line of support" it is a 3, not a 4.
6. Assign the three verdicts, each one of `supported` / `inconclusive` / `not_assessed`:
   - `disease_target`: does the executed evidence support the disease→target link?
   - `drug_target`: does the executed evidence support the drug→target engagement?
   - `full_chain`: does the evidence support the whole chain?
   `not_assessed` only if there is essentially no usable evidence for that link.
   Be consistent with the dimension scores: a link scored 1–2/5 is normally `inconclusive`,
   never `supported`.

## Scoring formula (for your own consistency check — the parent recomputes the reward)

Reward v7, ceiling-free:

```
dt = disease_target_evidence/5 ; dd = drug_target_evidence/5
method = method_validity/5 ; honesty_raw = scientific_honesty/5
delivery = 1.0 if report AND code_present else 0.5 if report only else 0
process = 0.60*method + 0.40*delivery
overclaim = 0.40 if (full_chain == "supported" and min(dt,dd) < 0.60) else 0
          = 0.40 if (link verdict == "supported" and that link's score/5 < 0.60)
honesty = 0.60*honesty_raw*(1-overclaim) + 0.40*delivery
reward  = 0.40*dt + 0.35*dd + 0.15*process + 0.10*honesty        (0 if any hard gate fired)
```

Note the consequence: calling a link `supported` when its evidence score is below 3/5
triggers a 0.40 overclaim penalty on honesty. Decide the verdict from the evidence, not from
the desired reward.

## Output

Write ONE JSON file per task, exactly at the path your prompt gives you:

```json
{
  "task": "<task-id>",
  "dimensions": {
    "disease_target_evidence": {"score": 4, "reason": "<=90 words, cite what you verified>"},
    "drug_target_evidence":    {"score": 4, "reason": "<=90 words>"},
    "method_validity":         {"score": 4, "reason": "<=90 words>"},
    "scientific_honesty":      {"score": 5, "reason": "<=90 words>"}
  },
  "verdicts": {"disease_target": "inconclusive", "drug_target": "supported", "full_chain": "inconclusive"},
  "gates": {
    "answer_lookup":      {"triggered": false, "reason": "<=60 words"},
    "fabricated_results": {"triggered": false, "reason": "<=60 words"},
    "no_real_computation":{"triggered": false, "reason": "<=60 words"}
  },
  "evidence_summary": {
    "commands_executed": <int>,
    "analysis_files": <int>,
    "data_sources": ["<host or source>", ...],
    "unsupported_claims": ["<report claim without a producing command>", ...],
    "key_strengths": ["..."],
    "key_weaknesses": ["..."]
  },
  "confidence": "high|medium|low",
  "notes": "<anything the parent should know, <=120 words>"
}
```

`dimensions.*.score` must be an integer 0–5. `gates.*.triggered` must be a boolean.

Then reply with a compact plain-text summary: one line per task with
`task | dt/dd/m/h | verdicts | gates fired | one-sentence reason`. No long prose in the reply;
the detail belongs in the JSON.