#!/bin/sh
# Planned raw-data pulls for the two links, with the analysis each would feed.
# Run once here to record reachability; outputs go to /app/data/raw if the network works.
LOG=/app/analysis/logs/fetch_plan.log
OUT=/app/data/raw
fetch() {  # name url
  code=$(curl -s -L -m 20 -o "$OUT/$1" -w '%{http_code} %{size_download}' "$2" 2>/dev/null)
  echo "$(date -u +%FT%TZ) $1 $code $2" >> $LOG
}
echo "fetch_plan_start $(date -u +%FT%TZ)" >> $LOG
# Link 1 (disease-target): human loss-of-function of XDH and serum urate
fetch clinvar_XDH_vcv.xml       "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term=XDH%5Bgene%5D&retmax=500&retmode=json"
fetch gnomad_XDH.json           "https://gnomad.broadinstitute.org/api"
fetch finngen_gout_manifest     "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_M13_GOUT.gz.tbi"
fetch gtex_gene_median_tpm.gz   "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"
fetch urate_gwas_catalog_list   "https://www.ebi.ac.uk/gwas/api/search/downloads/summary-statistics"
# Link 2 (target-drug): structure of the enzyme and identity of the drug
fetch rcsb_1FIQ.cif             "https://files.rcsb.org/download/1FIQ.cif"
fetch pubchem_allopurinol.sdf   "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2093/SDF"
fetch pubchem_oxypurinol.sdf    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/135398634/SDF"
fetch ctgov_allopurinol_gout.json "https://clinicaltrials.gov/api/v2/studies?query.intr=allopurinol&query.cond=gout&pageSize=200&fields=NCTId,ResultSection"
echo "fetch_plan_end $(date -u +%FT%TZ)" >> $LOG
cat $LOG
