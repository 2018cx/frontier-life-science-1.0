#!/bin/sh
# Executed 2026-12-18; URLs and retrieval order. Downstream scripts use these paths.
set -eu
mkdir -p data/raw analysis/tables analysis/logs
curl -L --fail --retry 2 -o data/raw/clinvar.vcf.gz https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz
curl -L --fail --retry 2 -o data/raw/MYH7_ensembl.json 'https://rest.ensembl.org/lookup/symbol/homo_sapiens/MYH7?content-type=application/json;expand=1'
curl -L --fail --retry 2 -o data/raw/P12883_uniprot.json https://rest.uniprot.org/uniprotkb/P12883.json
curl -L --fail --retry 2 -o data/raw/Q9BE39_uniprot.json https://rest.uniprot.org/uniprotkb/Q9BE39.json
curl -L --fail --retry 2 -o data/raw/GTEx_v8_gene_median_tpm.gct.gz https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz
curl -L --fail --retry 2 -o data/raw/GSE326720_counts.csv.gz https://ftp.ncbi.nlm.nih.gov/geo/series/GSE326nnn/GSE326720/suppl/GSE326720_ALL.GRCm38_99.rsem.genes.results.csv.gz
curl -L --fail --retry 2 -o data/raw/GSE326721_normcounts.txt.gz https://ftp.ncbi.nlm.nih.gov/geo/series/GSE326nnn/GSE326721/suppl/GSE326721_NormCounts.txt.gz
curl -L --fail --retry 2 -o data/raw/GSE332763_counts.csv.gz https://ftp.ncbi.nlm.nih.gov/geo/series/GSE332nnn/GSE332763/suppl/GSE332763_Raw_Counts_table.csv.gz
curl -L --fail --retry 2 -o data/raw/mavacamten_properties.json 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/117761397/property/IsomericSMILES,InChIKey,MolecularFormula,MolecularWeight,Title,CanonicalSMILES/JSON'
curl -L --fail --retry 2 -o data/raw/mavacamten.sdf 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/117761397/record/SDF?record_type=3d'
curl -L --fail --retry 2 -o data/raw/XB2_ideal.sdf https://files.rcsb.org/ligands/download/XB2_ideal.sdf

for id in 8QYR 8QYP 8QYQ 8QYU 9GZ1 9GZ2; do
  curl -L --fail --retry 2 -o data/raw/$id.cif https://files.rcsb.org/download/$id.cif
  curl -L --fail --retry 2 -o data/raw/pdb_${id}.json https://data.rcsb.org/rest/v1/core/entry/$id
  curl -L --fail --retry 2 -o data/raw/${id}_polymer_entity_1.json https://data.rcsb.org/rest/v1/core/polymer_entity/$id/1
done
for id in P13533 P12882 P13535; do
  curl -L --fail --retry 2 -o data/raw/${id}_uniprot.json https://rest.uniprot.org/uniprotkb/$id.json
done
# Gene-level GraphQL requests are supplied verbatim; the original local filenames retains raw records.
python3 - <<'PYG'
import requests,json
queries={
 'gnomad_v4_MYH7.json':'query { gene(gene_symbol: "MYH7", reference_genome: GRCh38) { gene_id variants(dataset: gnomad_r4) { variant_id rsids pos ref alt consequence transcript_id hgvsc hgvsp exome { ac an af filters } genome { ac an af filters } } } }',
 'gnomad_MYH7_constraint.json':'query { gene(gene_symbol: "MYH7", reference_genome: GRCh38) { gene_id gnomad_constraint { exp_lof obs_lof exp_mis obs_mis oe_lof oe_lof_lower oe_lof_upper oe_mis oe_mis_lower oe_mis_upper pli syn_z mis_z lof_z } } }'}
for file,query in queries.items():
 r=requests.post('https://gnomad.broadinstitute.org/api',json={'query':query},timeout=120)
 r.raise_for_status();assert len(r.json().get('errors',[]))==0
 open('data/raw/'+file,'w').write(r.text)
PYG
for acc in GSE326720 GSE326721 GSE332763; do
  curl -L --fail --retry 2 -o data/raw/${acc}_samples.txt 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='$acc'&targ=gsm&form=text&view=full'
done
sha256sum data/raw/clinvar.vcf.gz data/raw/gnomad_v4_MYH7.json data/raw/GSE326720_counts.csv.gz data/raw/GSE332763_counts.csv.gz data/raw/9GZ1.cif data/raw/9GZ2.cif > analysis/tables/input_checksums.sha256
