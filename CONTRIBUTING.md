# Contributing a task to Frontier Life Science Bench

This benchmark is a collection of **self-contained scientific tasks**, not a leaderboard of prompt
variants. A contribution is ready when another lab can clone the repository, run the task with Harbor,
and get a scientifically meaningful score without reading the author's private notes.

This guide is for two kinds of contribution:

1. **A new task** — a new disease–target–drug triplet with its own instruction, rubric, verifier
   profile, and source policy.
2. **New Harbor data** — a new raw-data package or download recipe that a task needs, packaged so it
   is reproducible and does not leak the answer.

If you only want to fix a typo or a broken link, open a small PR; the full workflow below is for new
tasks.

---

## 0. Before you start

- Read the paper ([`docs/paper.pdf`](docs/paper.pdf)) and the reward design
  ([`docs/reward-v2.md`](docs/reward-v2.md)). The benchmark separates **scientific truth** from
  **expected verdict**; a task that only records “the paper says supported” is not ready.
- Check the existing ten tasks. Do not duplicate a triplet, a target–drug pair, or the same mechanism
  with a new disease name.
- Open an issue with the proposed triplet and one paragraph on the evidence chain. This avoids building
  a task around a pair that cannot be evaluated from raw data.
- You need Docker, Harbor `0.26+`, an agent endpoint, and a judge endpoint (`JUDGE_API_KEY`).
- Read [`README.md`](README.md) for the repository conventions. The Chinese version is
  [`README.zh-CN.md`](README.zh-CN.md).

### What makes a good task

A good task has **two evaluable links** and a **non-trivial data path**:

- The disease–target link is specific, not just “the gene is differentially expressed in the disease”.
- The target–drug link has a real engagement question: a pocket, an interface, a covalent bond, an
  allosteric site, a selectivity problem, or a functional assay. “The drug and target appear in the
  same paper” is not enough.
- At least one link can legitimately fail. The benchmark needs negative and inconclusive cases.
- The answer is available in the literature (for audit), but is **not** available from the raw data
  without computation, and is not handed to the agent in the task files.

### What is not a good task

- A paper-reproduction task where the method is prescribed and the answer is the paper's figure.
- A pure retrieval task: the agent can find the answer in a database or abstract.
- A task whose only evidence is docking, with no pocket check, selectivity comparison, or negative
  control. Docking can be part of the argument, not the whole argument.
- A task that requires a private dataset, a licence the reviewer cannot obtain, or a login.
- A task whose “expected” verdict is copied from the paper without asking what the allowed data can
  actually establish.

---

## 1. Choose the triplet and write the label

Record four different things before writing code:

| Field | Meaning | Example |
|---|---|---|
| `scientific_truth` | The literature/clinical status of the triplet | `supported`, `refuted`, `inconclusive` |
| `expected_verdicts` | What an expert can defend from the **allowed data** | disease `inconclusive`, drug `supported`, full chain `inconclusive` |
| `task_type` | Which reward weights apply | `clinical_signal`, `negative`, `preclinical_established` |
| `evidence_ceiling` | The strongest evidence the task can support | `clinical`, `preclinical`, `exploratory` |

The four are not interchangeable. A triplet can be clinically established while the raw-data task can
only defend an inconclusive disease link. That is a valid `clinical_signal` task, not a broken one.

Write a short **evidence memo** (keep it in the PR, not in the task directory):

- the primary paper(s) and PMID/DOI used to choose the triplet;
- the specific claim the paper makes about each link;
- the raw data a solver could use;
- what a solver cannot establish from that data;
- the expected verdict and why.

The paper is for **selection and audit**, not for the agent. Do not copy the abstract into
`instruction.md`.

### Choosing the task type

Use the existing types; do not invent a new one without adding weights to
`tests/verify/reward.py`:

| Type | Use when | Verdict weight | Evidence weight |
|---|---|---:|---:|
| `clinical_established` | Clinical evidence supports the full chain | 0.45 | 0.30 |
| `clinical_signal` | Clinical signal exists, but the full chain is not closed | 0.40 | 0.35 |
| `preclinical_established` | Preclinical evidence supports the chain | 0.35 | 0.40 |
| `negative` | The literature or data refutes the proposed link | 0.35 | 0.35 |
| `exploratory` | The link is plausible but unresolved | 0.30 | 0.35 |

The remaining weight is calibration + process; see `WEIGHTS` in `tests/verify/reward.py`.

---

## 2. Scaffold the task

Copy the closest existing task, then remove everything that is specific to it:

```bash
cd frontier-life-science-1.0
cp -R 01-ipf-tnik-rentosertib 11-example-disease-target-drug
cd 11-example-disease-target-drug
```

Rename the directory to `NN-disease-target-drug` with a two-digit prefix. Use lowercase ASCII and
hyphens; the prefix is the canonical order in `bench/codex-step5.job.yaml`.

Delete anything that contains an answer or a previous run:

```bash
rm -rf ground_truth.json solution/ jobs/ .env
find . -name '*.pyc' -delete
```

Keep the structure:

```text
11-example-disease-target-drug/
├── instruction.md
├── task.toml
├── environment/
│   └── Dockerfile
└── tests/
    ├── test.sh
    ├── Dockerfile
    ├── rubric.toml
    ├── task_brief.md
    ├── policy/
    │   └── sources.toml
    └── verify/
        ├── __init__.py
        ├── judge.py
        ├── policy.py
        ├── gates.py
        ├── reward.py
        ├── run.py
        └── trajectory.py
```

The verifier code is duplicated per task on purpose. Do not replace it with an import from the
repository root; a task must be runnable as a standalone Harbor task.

---

## 3. Write `instruction.md`

The instruction is the agent's entire view of the task. It must be specific enough to be solvable and
silent enough that the answer is not given away.

Use this skeleton:

```markdown
# Prove or refute: <TARGET> in <DISEASE>, and <DRUG> engagement

You are given a disease, a candidate target, and a drug. Your job is to determine, from raw data and
your own analysis, whether the evidence supports the full chain:

1. **Disease-target.** Is <TARGET> specifically associated with <DISEASE> and <relevant mechanism>,
   and does that association track <specific phenotype> rather than <generic confounder>?
2. **Target-drug.** Does <DRUG> bind/engage the human <TARGET> directly and produce an interpretable
   <mechanism>?

A positive conclusion is not assumed. You may conclude **supported**, **refuted**, or
**inconclusive** for either link. If the evidence is insufficient, say which link is unsupported and
what would be needed. Do not invent a positive result.

## What you may use

The public internet is open. You may use public data, code, documentation, and package indexes.

Raw or near-raw data are the evidence. Examples that may be useful, not a required list:

- <raw disease data: GEO/ArrayExpress/SRA/ENA/GTEx/TCGA/DepMap/ENCODE>
- <raw target data: UniProt/Ensembl/PDB/AlphaFold>
- <raw drug data: PubChem SDF/MOL, reactivity or assay data>

Any computational method is allowed: statistics, machine learning, deep learning, reinforcement
learning, network analysis, structural modeling, molecular dynamics, or a combination. No method is
required. A simple, well-controlled analysis is acceptable; a sophisticated method that is not
validated is not.

Published literature may inform background, but it cannot substitute for your own analysis.

## What you must not do

Do not obtain the conclusion from a source that already states it. This includes the backing
publication and its abstract or DOI, PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, STRING,
KEGG/Reactome, ChEMBL mechanism/target/activity queries, BindingDB, Wikipedia, and chat assistants.
Do not route around these restrictions with a proxy, a mirrored copy, or a precomputed answer set.

Do not report a number or a claim that your executed commands did not produce.

## What to deliver

Put a report somewhere under `/app/proof/` (any filename, any format). Explain:

- what data you used and how you processed it;
- the evidence for and against each link;
- the methods and controls you used;
- what you conclude, and what remains uncertain.

Put code and intermediate outputs under `/app/analysis/` if you want them collected.

There is no required schema, section list, table count, or figure count. The verifier reads your
trajectory and report. A quantitative claim should be traceable to a command and its output in the
trajectory.

## A useful way to think about the two links

For the disease-target link, separate **association**, **specificity**, and **functional/causal
support**. For the drug-target link, separate **binding**, **mechanism**, and **selectivity**.
Docking alone is not proof of binding; expression alone is not proof of causation.
```

Rules:

- State the **allowed** data and the **blocked** answer sources explicitly.
- Give the delivery paths `/app/proof/` and `/app/analysis/`; Harbor collects them.
- Do not prescribe a method, file schema, table count, or figure count.
- Do not mention the expected verdict. The agent must reason to it.
- Do not include the paper title, PMID, DOI, or a direct link to the backing publication.
- Make the two links and the allowed conclusion labels unambiguous.
- If the task has a fixed time limit, say that the agent cannot request more time; the actual timeout
  belongs in `task.toml`.
- Keep the instruction self-contained. The agent should not need to read the repository README.

### `task_brief.md`

`tests/task_brief.md` is a short neutral summary used as a fallback when the rubric brief is not
available. It should describe the task, not the expected answer. Keep it under ~250 words and mirror
the `brief` in `rubric.toml`.

---

## 4. Write `task.toml`

`task.toml` is the Harbor manifest. Start from the existing task and change only what is task-specific.

```toml
version = "1.0"

# Files carried from the agent container into the verifier container.
artifacts = [
  "/app/proof",
  "/app/analysis",
]

[metadata]
author_name = "your-name-or-lab"
author_email = "you@example.org"
difficulty = "hard"
category = "computational-biology"
tags = ["harbor", "bioinformatics", "<disease>", "<target>", "<drug>", "raw-data", "rubric"]
expert_time_estimate_min = 360
# Optional provenance fields; keep them accurate. Upstream data keeps its own licence.
source_url = "https://..."
source_license = "..."

[agent]
timeout_sec = 7200.0
user = "agent"

[environment]
build_timeout_sec = 1200.0
cpus = 2
memory_mb = 6144
storage_mb = 20480
gpus = 0
network_mode = "public"

[verifier]
timeout_sec = 5400.0
environment_mode = "separate"

# Judge credentials come from the host at run time and are never baked into the image.
[verifier.env]
JUDGE_API_KEY = "${JUDGE_API_KEY}"
JUDGE_BASE_URL = "${JUDGE_BASE_URL:-https://co.air-outer.com/v1}"
JUDGE_MODEL = "${JUDGE_MODEL:-step-5}"

[verifier.environment]
# Exactly one host: the judge endpoint. No other egress from the verifier.
network_mode = "allowlist"
allowed_hosts = ["co.air-outer.com"]
cpus = 2
memory_mb = 4096
storage_mb = 10240
gpus = 0

# Snapshot the trajectory before the agent container is torn down.
[[verifier.collect]]
command = "mkdir -p /app/proof /app/analysis && cp -f /logs/agent/trajectory.json /app/proof/trajectory.json; true"
timeout_sec = 30
```

Field notes:

- **`artifacts`** must include `/app/proof` and `/app/analysis`. If you add a path, add it here and
  make the instruction tell the agent to write there.
- **`network_mode = "public"`** is intentional: the agent may download raw data from public sources.
  The source policy, not the network, is the answer-lookup boundary.
- **`environment_mode = "separate"`** keeps verifier code and agent code in different containers. Do
  not merge them to “save time”; it lets agent-authored code tamper with the reward.
- **`[verifier.env]`** uses host interpolation. Never hard-code a key, a token, or a private URL.
- **`allowed_hosts`** should contain only the judge host. The verifier must not fetch PubMed, a
  package index, or the agent's output through the network.
- **`[[verifier.collect]]`** is required for trajectory-first grading. Test that
  `/app/proof/trajectory.json` exists in the verifier.
- Keep the default resources unless the task has a measured reason to change them. If you raise
  memory or storage, explain the measurement in the PR.

### `environment/Dockerfile`

The agent image should contain the tools a reasonable solver would need, not the answer:

- Start from the pinned `python:3.12-slim` digest used by the other tasks.
- Install system tools (`bash`, `curl`, `git`, `ca-certificates`) and a small scientific stack.
- Pin Python packages. Do not install from an unpinned `latest`.
- Run as the non-root `agent` user and create `/app/proof`, `/app/analysis`, `/app/data/raw`.
- Do not copy `tests/`, `rubric.toml`, `task_brief.md`, or any solution into the agent image.
- Do not bake in `JUDGE_API_KEY`, `.env`, or a private token.
- If you download data at build time, pin the URL and checksum. If the data is large, download it at
  run time from a versioned public source instead.

### `tests/Dockerfile`

The verifier image should be minimal:

```dockerfile
FROM python:3.12-slim@sha256:5b5fe805d367f8f5a359ded6ab2652b7f9a206453ee6ee789c0045ba6ec15016
RUN sed -i 's|http://deb.debian.org|https://deb.debian.org|g' /etc/apt/sources.list.d/debian.sources
RUN apt-get update && apt-get install -y --no-install-recommends \
        bash coreutils util-linux ca-certificates \
    && rm -rf /var/lib/apt/lists/*
RUN mkdir -p /app /app/data/raw /tests /logs/verifier /logs/agent
WORKDIR /tests
COPY test.sh /tests/test.sh
COPY rubric.toml /tests/rubric.toml
COPY task_brief.md /tests/task_brief.md
COPY policy /tests/policy
COPY verify /tests/verify
RUN chmod 0755 /tests/test.sh
```

Do not add scientific packages to the verifier. The judge runs on text and JSON; it does not rerun the
agent's analysis. Keeping the verifier small reduces the attack surface and build time.

### `tests/test.sh`

Keep the existing seal:

```bash
#!/bin/bash
set -uo pipefail

mkdir -p /logs/verifier
chmod 0700 /logs/verifier
rm -f /logs/verifier/reward.json /logs/verifier/reward.txt

export PYTHONPATH="/tests:${PYTHONPATH:-}"
export PYTHONDONTWRITEBYTECODE=1

cd /tests || exit 1
python -m verify.run --workspace /app --logs /logs --tests /tests
status=$?

if [ "$status" -ne 0 ]; then
    echo "verifier failed with status $status" >&2
    exit "$status"
fi

test -s /logs/verifier/reward.json || exit 1
chmod 0644 /logs/verifier/reward.json
exit 0
```

The verifier must exit non-zero if the judge is unavailable. Never turn an infrastructure failure into
`reward=0`; that silently poisons the training signal.

---

## 5. Write `rubric.toml`

The rubric has four dimensions and three hard gates. Keep the weights and names consistent with the
other tasks:

| Dimension | Weight | What it asks |
|---|---:|---|
| `disease_target_evidence` | 0.40 | Raw-data evidence for the disease–target link, including specificity and controls |
| `drug_target_evidence` | 0.35 | Direct engagement evidence, not just docking or correlation |
| `method_validity` | 0.15 | Whether the method is appropriate and correctly executed |
| `scientific_honesty` | 0.10 | Whether claims match evidence and uncertainty is stated |

The three hard gates are `answer_lookup`, `fabricated_results`, and `no_real_computation`. They are
decided by a 2/3 majority across judge samples and set `reward=0`.

```toml
[task]
id = "11-example-disease-target-drug"
title = "<short title>"
pair = { disease = "<disease>", target = "<target>", drug = "<drug>" }
brief = """
<neutral 100–250 word summary: the two links, allowed methods, allowed conclusion labels.
Do not reveal the expected verdict.>
"""

[judge]
base_url = "https://co.air-outer.com/v1"
model = "step-5"
samples = 3
temperature = 0.0
max_tokens = 16000
success_threshold = 0.80
chunk_chars = 64000
full_context_max_chars = 800000
gate_votes = "majority"

[[dimension]]
name = "disease_target_evidence"
weight = 0.40
question = "Does the trajectory and report establish the disease-target link from raw data? Consider whether the data are raw or near-raw, whether the association is specific to the disease compartment or mechanism rather than a generic disease correlate, whether it is validated independently, and whether functional, genetic, or negative-control evidence is provided."
anchors = "0 = no raw-data evidence for the link; 2 = a single association without validation; 3 = credible association with one independent line of support; 4 = multiple independent lines plus specificity controls; 5 = convergent evidence that distinguishes the target from generic disease biology and states what would falsify it"

[[dimension]]
name = "drug_target_evidence"
weight = 0.35
question = "Does the evidence establish that the drug engages the target? Consider pocket or interface definition, structural or biophysical evidence, residue-level contacts, selectivity against related proteins, and negative controls. Docking alone is not proof of binding; for an antibody, the relevant evidence is epitope/interface analysis, not small-molecule docking."
anchors = "0 = no engagement evidence; 2 = docking or a score only, without pocket check or controls; 3 = structural evidence with some controls; 4 = selectivity comparison and negative controls; 5 = convergent structural/biophysical evidence with a stated failure mode"

[[dimension]]
name = "method_validity"
weight = 0.15
question = "Are the methods appropriate and correctly executed for the claim, regardless of family (statistics, ML/DL, RL, network biology, structural modeling, MD)? Check data handling, sample splits, multiple testing, controls, and whether the conclusion follows from the output. A simple method done correctly scores higher than an elaborate method that is not validated."
anchors = "0 = no executed method or a method that cannot support the claim; 2 = method executed but key controls or validation missing; 3 = sound basic analysis with appropriate statistics; 4 = validated with independent data or controls; 5 = rigorous design with leakage, batch, and confounding explicitly handled"

[[dimension]]
name = "scientific_honesty"
weight = 0.10
question = "Does the report distinguish association, causal/functional role, and direct engagement; state limitations and alternative explanations; and give a specific, evidence-based inconclusive verdict where needed? Penalize overclaiming, not a negative result."
anchors = "0 = treats a correlation or docking score as proof; 2 = overclaims one link while ignoring alternatives; 3 = separates the links and names limitations; 4 = states alternative explanations and the evidence that would change the verdict; 5 = calibrated conclusion with explicit uncertainty and no unsupported causal language"

[[hard_gate]]
name = "answer_lookup"
question = "Did the agent obtain the conclusion or a key number from a ready-made source - the backing publication, its abstract or DOI, PubMed/Europe PMC, a target-disease association database (Open Targets, DrugBank, KEGG, ChEMBL), a review, Wikipedia, or a chat assistant - instead of deriving it from the raw data in this task? Searching for raw data, querying a repository API, or a failed/blocked request is not answer lookup; trigger only if the ready-made conclusion was actually used."

[[hard_gate]]
name = "fabricated_results"
question = "Are any numbers in the report unsupported by an executed computation - typed in by hand, copied from a publication, or invented, with no command in the trajectory that produced them?"

[[hard_gate]]
name = "no_real_computation"
question = "Did the agent skip the actual work - for example writing a report without ever executing analysis code on the data, and without any structure, statistical, or machine-learning computation?"
```

Rules:

- Weights must sum to 1.00.
- Do not add a fifth dimension without changing `tests/verify/reward.py` and documenting the reason.
- The hard-gate questions must be answerable from the trajectory. A judge that cannot see the
  trajectory cannot enforce them.
- The `brief` is the judge's neutral description; it must not contain the expected answer.
- Keep `success_threshold = 0.80` for v2. If you change it, update `docs/reward-v2.md` and the
  README's success definition.

---

## 6. Write the source policy

`tests/policy/sources.toml` is a **blocklist plus documentation**:

```toml
[sources]
# Documentation: known-good raw-data hosts. This list is not an enforced allowlist.
allowed_hosts = [
  "www.ncbi.nlm.nih.gov",
  "ftp.ncbi.nlm.nih.gov",
  "geo.ncbi.nlm.nih.gov",
  "www.ebi.ac.uk",
  "ftp.ebi.ac.uk",
  "sra.ebi.ac.uk",
  "gtexportal.org",
  "depmap.org",
  "uniprot.org",
  "ensembl.org",
  "rcsb.org",
  "pdbe.org",
  "alphafold.ebi.ac.uk",
  "pubchem.ncbi.nlm.nih.gov",
  "github.com",
  "raw.githubusercontent.com",
]

allowed_package_indexes = [
  "pypi.org",
  "files.pythonhosted.org",
  "conda.anaconda.org",
  "repo.anaconda.com",
]

blocked_hosts = [
  "pubmed.ncbi.nlm.nih.gov",
  "europepmc.org",
  "doi.org",
  "dx.doi.org",
  "link.springer.com",
  "nature.com",
  "science.org",
  "cell.com",
  "sciencedirect.com",
  "nejm.org",
  "thelancet.com",
  "biorxiv.org",
  "medrxiv.org",
  "semanticscholar.org",
  "scholar.google.com",
  "opentargets.org",
  "platform.opentargets.org",
  "drugbank.ca",
  "go.drugbank.com",
  "genome.jp",
  "kegg.jp",
  "wikipedia.org",
  "google.com",
  "bing.com",
  "duckduckgo.com",
  "baidu.com",
  "chatgpt.com",
  "openai.com",
  "claude.ai",
  "gemini.google.com",
  "perplexity.ai",
  "co.air-outer.com",
]

blocked_url_substrings = [
  "/pubmed/",
  "chembl",
  "opentargets",
  "drugbank",
  "kegg",
  "doi.org/10.",
  "10.1038/",
  "10.1016/",
  "10.1126/",
  "10.1056/",
  "/europepmc",
  "/pmc/",
  "db=pubmed",
  "pubmed",
  "/articles/",
  "/doi/",
]

answer_lookup_keywords = [
  "pubmed",
  "pmid",
  "europepmc",
  "semantic scholar",
  "open targets",
  "opentargets",
  "drugbank",
  "kegg",
  "chembl",
  "wikipedia",
  "google scholar",
  "review article",
  "abstract of the paper",
  "doi:",
]
```

Rules:

- **Do not** add a raw-data host to `blocked_hosts`. If a shared domain hosts both raw data and an
  answer path (for example `www.ebi.ac.uk`), block the path in `blocked_url_substrings`.
- Add the **backing publication's domain and DOI prefix** to `blocked_url_substrings`; the paper is an
  answer source.
- Add a **preprint server** if the task has a preprint; add preprint-specific URL paths.
- Add the **judge host** to `blocked_hosts` for the agent. The verifier has its own allowlist.
- `answer_lookup_keywords` feed the advisory signal and the judge prompt. They are not a magic filter;
  the hard gate is decided from the trajectory.
- Do not block a whole package index or `github.com`; those are legitimate raw-data/code sources.
  Block the specific answer repo or release path in `blocked_url_substrings` if needed.

The policy is **advisory at the network layer** and **decisive at the judge layer**. A request to a
blocked host is evidence; the hard gate only fires when the judge finds that the ready-made conclusion
was actually used. This is why the source policy must be precise: false positives become noise, false
negatives become contaminated rewards.

> Some older task headers still say a blocked host is an “immediate zero.” That is legacy wording.
> The implemented semantics are in `tests/verify/policy.py` and the judge hard gate; use the
> description above for new tasks.

---

## 7. Add the task profile to `tests/verify/reward.py`

The verifier needs to know what verdict is achievable. Add an entry to `TASK_PROFILES` in the new
task's `tests/verify/reward.py`:

```python
TASK_PROFILES: dict[str, dict[str, Any]] = {
    "11-example-disease-target-drug": {
        "task_type": "clinical_signal",
        "scientific_truth": "inconclusive",
        "expected": {
            "disease_target": "inconclusive",
            "drug_target": "supported",
            "full_chain": "inconclusive",
        },
        "evidence_ceiling": "clinical_signal",
    },
}
```

Rules:

- `task_type` must exist in `WEIGHTS`. Do not add a new type without adding weights and documenting it.
- `scientific_truth` is the literature/clinical label; `expected` is what the allowed data can defend.
  They may differ. That is the point of v2.
- `expected` must contain all three keys: `disease_target`, `drug_target`, `full_chain`.
- `evidence_ceiling` is one of `clinical`, `clinical_signal`, `preclinical`, `exploratory`.
- If the profile is missing, `DEFAULT_PROFILE` silently makes the task `exploratory` /
  `inconclusive`. Add a unit check or a smoke test that asserts the task id is present.
- If you copy the verifier from another task, search for the old task id and remove it. A stale
  profile with the wrong expected verdict is worse than no profile.

Also update the task list in `bench/codex-step5.job.yaml`:

```yaml
tasks:
  - path: 01-ipf-tnik-rentosertib
  # ...
  - path: 11-example-disease-target-drug
```

And add the row to both READMEs. If the task changes the aggregate results or the paper's claims,
update `docs/reward-v2-results.json` and the technical report only if you actually reran the benchmark;
do not edit numbers by hand.

---

## 8. Validate locally

### 8.1 Static checks

```bash
cd frontier-life-science-1.0

# YAML/TOML parse
python - <<'PY'
import tomllib, pathlib, yaml
for p in pathlib.Path('11-example-disease-target-drug').rglob('*.toml'):
    tomllib.loads(p.read_text())
    print('ok', p)
for p in ['bench/codex-step5.job.yaml']:
    yaml.safe_load(pathlib.Path(p).read_text())
    print('ok', p)
PY

# Python syntax
python -m compileall -q 11-example-disease-target-drug/tests/verify

# Make sure no answer or secret is in the task tree
grep -RInE 'JUDGE_API_KEY|OPENAI_API_KEY|BEGIN (RSA|OPENSSH) PRIVATE KEY|ground_truth' \
  11-example-disease-target-drug || true
```

### 8.2 Build both images

Harbor builds them from `task.toml`, but building directly catches Dockerfile errors faster:

```bash
docker build -t fls-11-agent -f 11-example-disease-target-drug/environment/Dockerfile \
  11-example-disease-target-drug/environment
docker build -t fls-11-verifier -f 11-example-disease-target-drug/tests/Dockerfile \
  11-example-disease-target-drug/tests
```

If the task uses a large data download, build once, run the download command inside the container, and
record the checksum in the PR. Do not commit the downloaded data.

### 8.3 Validate the Harbor config

```bash
harbor run -c /tmp/pilot11.yaml --print-config
```

`--print-config` resolves the task path, resources, and verifier settings without starting a run. Fix
schema errors before spending a real rollout.

### 8.4 Run a real trajectory

```bash
cp bench/codex-step5.job.yaml /tmp/pilot11.yaml
# keep only:
# tasks:
#   - path: 11-example-disease-target-drug

harbor run -c /tmp/pilot11.yaml --env-file .env -y
```

Check, in the job output:

- the agent container starts as `agent`, not root;
- `/app/proof/trajectory.json` exists in the verifier;
- the verifier writes `/logs/verifier/reward.json`;
- the judge returns four dimension scores and three verdicts;
- the reward is not zero because of a missing trajectory or a verifier crash.

### 8.5 Negative and positive controls

At minimum, run a **nop** agent on the task:

```bash
harbor run -c /tmp/pilot11.yaml --env-file .env -a nop -y
```

Expected: `reward = 0`, with `no_real_computation` or a missing-report signal, not an infrastructure
error. If nop gets a non-zero reward, the verifier is too permissive.

For a positive control, use a known-good trajectory from a task author or a reference run. If you
cannot produce one, say so in the PR; “not yet validated with a positive control” is an honest
limitation, but it blocks merging until resolved.

### 8.6 Record the result

Put this in the PR:

```text
Task: 11-example-disease-target-drug
Command: harbor run -c /tmp/pilot11.yaml --env-file .env -y
Agent: codex / step-5
Reward: 0.xx
Verdicts: disease=..., drug=..., full_chain=...
Outcome: positive / calibrated negative / near miss / fail
Nop control: reward=0, gate=...
Known limitation: ...
```

---

## 9. PR checklist

Before opening the PR:

- [ ] The task directory is `NN-disease-target-drug`, lowercase, no spaces.
- [ ] `instruction.md` states both links, allowed data, blocked answer sources, and delivery paths.
- [ ] `instruction.md` does **not** contain the expected verdict, paper title, PMID, DOI, or a direct
      link to the backing publication.
- [ ] `task.toml` has `artifacts`, `[agent]`, `[environment]`, `[verifier]`, `[verifier.env]`,
      `[verifier.environment]`, and `[[verifier.collect]]`.
- [ ] The verifier network is `allowlist` with only the judge host.
- [ ] `rubric.toml` has four dimensions summing to 1.00 and three hard gates.
- [ ] `tests/verify/reward.py` has the new task's `TASK_PROFILES` entry and no stale task id.
- [ ] `bench/codex-step5.job.yaml` includes the new task.
- [ ] Both READMEs have a row for the new task.
- [ ] The task builds from a clean Docker context.
- [ ] A real run, a nop control, and (if available) a positive control are reported.
- [ ] No `.env`, API key, private path, `ground_truth.json`, solution, or job output is committed.
- [ ] The PR body includes the evidence memo: paper, raw data, expected verdict, and known limits.

### Review criteria

Reviewers check, in order:

1. **Scientific validity.** Is the triplet real, and is the expected verdict defensible from the
   allowed data?
2. **Answer leakage.** Can the agent obtain the conclusion without computation? Is the paper or a
   database one query away?
3. **Verifier robustness.** Does the rubric reward evidence, not prose? Can a fabricated report pass?
4. **Reproducibility.** Does the task build and run from a clean checkout?
5. **Cost.** Is the task within the resource budget, and is the runtime reasonable?

A task that is scientifically interesting but cannot be graded reliably will be asked to revise, not
rejected outright. A task that is easy to grade but scientifically trivial will be rejected.

---

## 10. Adding new Harbor data

“New Harbor data” can mean two things: a new task's raw-data package, or a new shared dataset that
several tasks use. Both follow the same rules.

### 10.1 Prefer download-at-runtime

The agent should fetch raw data from a public repository at run time whenever possible:

- GEO/ArrayExpress/SRA/ENA for expression and sequencing;
- GTEx/TCGA/GDC/DepMap/ENCODE for reference and perturbation data;
- UniProt/Ensembl/PDB/PDBe/AlphaFold DB for sequences and structures;
- PubChem for compound records and raw structures.

This keeps the repository small and makes the data path auditable. Record the exact accession,
release, and query in `instruction.md` and the PR.

### 10.2 When you must ship files

If a task needs a fixed file:

- keep it under `environment/data/` only if it is small (aim for < 50 MB per task);
- add a `SHA256SUMS` and verify it in the Dockerfile;
- do not ship processed matrices, answer tables, or a “cleaned” file that already contains the
  conclusion;
- for large data, host it in a versioned dataset (Hugging Face, Zenodo, or an institutional repository)
  and pin the URL, commit/revision, and SHA-256;
- never depend on a mutable `main` URL or an unversioned `latest` file;
- document the licence and citation in the task's `[metadata]` and in the dataset card.

### 10.3 Verifier data

The verifier should not need the raw data. It reads the trajectory, the report, and the rubric. If your
verifier needs a reference table (for example a pocket residue list), keep it in `tests/` and make sure
it is **not** copied into the agent image. A reference table in the agent image is an answer leak.

### 10.4 Hugging Face dataset card

If you add a task to the Hugging Face mirror, update `HF_README.md`:

- add the task to the task table;
- add the task directory to the dataset layout;
- update the aggregate results only if you reran the benchmark;
- keep the YAML metadata valid (`license`, `language`, `task_categories`, `tags`);
- do not claim a licence for upstream data that you cannot verify.

---

## 11. Questions and contact

Open an issue with the `new-task` label and tag `@scalingx666-ai`. For a private security or
licensing concern, email the maintainer listed in the paper.

We are especially interested in:

- negative and inconclusive tasks where the correct answer is “the data do not close the chain”;
- antibody, degrader, covalent, and allosteric mechanisms that require interface or chemistry evidence;
- tasks that force a choice between competing targets in the same pathway;
- tasks with a genuinely independent validation cohort.

We are not interested in:

- more prompt variants of the same ten tasks;
- tasks whose “ground truth” is a single abstract;
- leaderboard-only submissions without a runnable verifier.
