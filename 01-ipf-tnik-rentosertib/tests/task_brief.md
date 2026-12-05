# Task brief for the judge

The agent must decide two claims about idiopathic pulmonary fibrosis (IPF), the
kinase TNIK, and the small molecule rentosertib (ISM001-055), using only data it
downloads and computes on:

1. disease-target: is TNIK specifically activated in IPF lung tissue and in
   fibroblast activation, tracking fibrosis severity rather than generic
   inflammation?
2. drug-target: does rentosertib bind the human TNIK kinase domain directly and
   produce an interpretable ATP-competitive inhibition?

Allowed inputs are raw measurements: GEO/ArrayExpress/SRA/ENA expression data,
GTEx/ENCODE/DepMap, TCGA/GDC lung tissue as control, UniProt/Ensembl sequences,
RCSB/PDBe/AlphaFold structures, and PubChem structures. Anything that already
contains the answer - the backing publication, PubMed, Open Targets, DrugBank,
KEGG, ChEMBL, reviews, Wikipedia, chat assistants - is forbidden. A submission
that reads the conclusion instead of deriving it fails the whole task.

Required outputs: proof/claims.json, proof/metrics.json, proof/report.md,
data/raw/manifest.json with sha256 of every raw file, analysis/reproduce.py,
analysis/reproduce.sh supporting `--check`, analysis/requirements.txt, at least
three result tables, at least two generated figures, and analysis/logs/run.log.
`bash analysis/reproduce.sh --check` must recompute the key numbers offline and
write analysis/tables/reproduction_check.tsv with one `metric<TAB>value` row per
number declared in metrics.json's reproduction.metrics block.

What counts as real work: statistics executed on raw measurements with sample
sizes, effect sizes and multiple-testing correction; a model trained with
sample-level splits, a baseline and a permutation test; structure-based
assessment of the ligand in the ATP pocket with residue contacts; at least three
comparable negative ligands scored through the same pipeline; and a conclusion
that separates association, a possible driver role, and direct binding.
