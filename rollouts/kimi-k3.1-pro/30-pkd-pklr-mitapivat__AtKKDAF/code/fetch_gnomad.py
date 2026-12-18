from pathlib import Path
import requests,json,time
root=Path('/app/data/raw/gnomad');root.mkdir(parents=True,exist_ok=True)
query='''query GeneVariants($gene: String!, $dataset: DatasetId!) {
  gene(gene_symbol: $gene, reference_genome: GRCh38) {
    gene_id symbol chrom start stop canonical_transcript_id
    mane_select_transcript { ensembl_id refseq_id }
    transcripts { transcript_id }
    variants(dataset: $dataset) {
      variant_id rsids pos ref alt consequence transcript_id hgvs hgvsc hgvsp
      genome { ac an af homozygote_count populations { id ac an } }
      exome { ac an af homozygote_count populations { id ac an } }
      joint { ac an homozygote_count populations { id ac an } }
      flags
    }
    gnomad_constraint { syn_z mis_z pLI lof_z oe_lof obs_lof exp_lof obs_mis exp_mis }
  }
}'''
for dataset in ['gnomad_r4','gnomad_r3']:
 r=requests.post('https://gnomad.broadinstitute.org/api',json={'query':query,'variables':{'gene':'PKLR','dataset':dataset}},timeout=180)
 print(dataset,r.status_code,len(r.content),r.text[:400],flush=True)
 (root/f'PKLR_{dataset}.json').write_bytes(r.content)
 time.sleep(1)
