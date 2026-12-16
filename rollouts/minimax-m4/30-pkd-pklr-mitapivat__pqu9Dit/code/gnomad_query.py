#!/usr/bin/env python3
import requests, netutil, json, sys, os
netutil.install(); url='https://gnomad.broadinstitute.org/api'
def run(q,out):
 try:
  r=requests.post(url,json={'query':q,'variables':{'gene_id':'ENSG00000143627','reference_genome':'GRCh38'}},timeout=600)
  print(r.status_code,len(r.content)); print(r.text[:500] if r.status_code!=200 else '')
  if r.status_code==200:
   json.dump(r.json(),open(out,'w'),indent=1); return r
 except Exception as e:
  print('API_EXCEPTION',type(e).__name__,str(e)[:200])
 if os.path.exists(out):
  print('USING_CACHED',out); return None
 raise RuntimeError('gnomAD API unavailable and no cached response')
q='''query Gene($gene_id: String!, $reference_genome: ReferenceGenomeId!) {
 gene(gene_id: $gene_id, reference_genome: $reference_genome) {
  reference_genome gene_id gene_version symbol gencode_symbol hgnc_id ncbi_id name chrom start stop strand canonical_transcript_id
  gnomad_constraint { exp_lof exp_mis exp_syn obs_lof obs_mis obs_syn oe_lof oe_lof_lower oe_lof_upper oe_lof_percentile oe_mis oe_mis_lower oe_mis_upper oe_syn oe_syn_lower oe_syn_upper lof_z mis_z syn_z pli pLI flags }
  exac_constraint { exp_lof exp_mis exp_syn obs_lof obs_mis obs_syn lof_z mis_z syn_z pli pLI }
  transcripts { transcript_id transcript_version start stop strand }
  variants(dataset: gnomad_r4) { variant_id chrom pos ref alt rsids consequence hgvsc hgvsp lof lof_filter lof_flags exome { ac an homozygote_count hemizygote_count af ac_hom ac_hemi filters } genome { ac an homozygote_count hemizygote_count af ac_hom ac_hemi filters } joint { ac an homozygote_count hemizygote_count filters } }
 }
}'''
run(q,'/app/data/raw/gnomad_pkLR_gene.json')
