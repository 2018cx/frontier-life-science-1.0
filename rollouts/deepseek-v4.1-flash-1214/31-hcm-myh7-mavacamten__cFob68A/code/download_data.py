#!/usr/bin/env python3
"""Reproducible download of all raw inputs used in the MYH7/mavacamten report."""
import os,sys,json,gzip
sys.path.insert(0,'/app/analysis')
import net
from remote_zip import RemoteZip
RAW='/app/data/raw';os.makedirs(RAW,exist_ok=True)
files={
 'uniprot_P12883.json':'https://rest.uniprot.org/uniprotkb/P12883.json',
 'uniprot_Q9BE39.json':'https://rest.uniprot.org/uniprotkb/Q9BE39.json',
 'gtex_v8_gene_median_tpm.gct.gz':'https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz',
 'gnomad_v4.1_constraint.tsv':'https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv',
 'pubchem_mavacamten_3d.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/117761397/SDF?record_type=3d',
 'pubchem_mavacamten_2d.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/117761397/SDF?record_type=2d',
 'pubchem_mavacamten_assays.json':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/117761397/assaysummary/JSON',
 'ligand_XB2.cif':'https://files.rcsb.org/ligands/download/XB2.cif',
 'ligand_XB2_ideal.sdf':'https://files.rcsb.org/ligands/download/XB2_ideal.sdf',
 '8QYR.cif.gz':'https://files.rcsb.org/download/8QYR.cif.gz',
 '8QYQ.cif.gz':'https://files.rcsb.org/download/8QYQ.cif.gz',
 '9GZ2.cif.gz':'https://files.rcsb.org/download/9GZ2.cif.gz',
}
for fn,url in files.items():
 try:net.download(url,os.path.join(RAW,fn));print('ok',fn,os.path.getsize(os.path.join(RAW,fn)))
 except Exception as e:print('FAILED',fn,e)
# gnomAD MYH7 variant GraphQL snapshot
gp=os.path.join(RAW,'gnomad_myh7_variants.json')
if not os.path.exists(gp):
 q='''query { gene(gene_symbol:"MYH7", reference_genome:GRCh38) { gene_id canonical_transcript_id variants(dataset:gnomad_r4) { variant_id pos ref alt exome { ac an } genome { ac an } joint { ac an } transcript_consequence { hgvsp } } } }'''
 h={'User-Agent':'Mozilla/5.0','Content-Type':'application/json','Referer':'https://gnomad.broadinstitute.org/'}
 r=net.get('https://gnomad.broadinstitute.org/api',params={'query':q},headers=h,timeout=120);r.raise_for_status();open(gp,'w').write(r.text)
# ClinVar MYH7 summaries
cp=os.path.join(RAW,'clinvar_myh7_esummaries.jsonl')
if not os.path.exists(cp):
 import time
 base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
 r=net.get(base+'esearch.fcgi',params={'db':'clinvar','term':'MYH7[gene]','retmode':'json','retmax':10000});r.raise_for_status();ids=r.json()['esearchresult']['idlist']
 with open(cp,'w') as f:
  for i in range(0,len(ids),350):
   rr=net.get(base+'esummary.fcgi',params={'db':'clinvar','id':','.join(ids[i:i+350]),'retmode':'json'},timeout=90);rr.raise_for_status();res=rr.json()['result']
   for u in ids[i:i+350]:
    if u in res:f.write(json.dumps({'uid':u,'record':res[u]},separators=(',',':'))+'\n')
   time.sleep(.4)
# Zenodo acute movies are very large; extract by byte-range only on first run.
url='https://zenodo.org/api/records/15389034/files/data_acute_drug_treatment.zip/content'
want={
 'mava':'data_acute_drug_treatment/mavacamten_0p1uM/2022_10_13_20kPa_Diff389_Day28_01uM_Mavacamten_Well4_lif_Series044.tif',
 'mava2':'data_acute_drug_treatment/mavacamten_0p1uM/2022_10_13_20kPa_Diff389_Day28_01uM_Mavacamten_Well4_lif_Series004.tif',
 'mava3':'data_acute_drug_treatment/mavacamten_0p1uM/2022_10_22_20kPa_Diff427_Day23_01uM_Mavacamten_Well4_lif_Series034.tif',
 'control':'data_acute_drug_treatment/control/2022_10_13_20kPa_Diff389_Day28_Control_Well3_lif_Series010.tif',
 'control2':'data_acute_drug_treatment/control/2022_10_13_20kPa_Diff389_Day28_Control_Well5_lif_Series030.tif'}
if not all(os.path.exists(os.path.join(RAW,'acute_'+k+'.tif')) for k in want):
 z=RemoteZip(url)
 for k,n in want.items():
  p=os.path.join(RAW,'acute_'+k+'.tif')
  if os.path.exists(p):continue
  b=z.read_parallel(n,workers=96);open(p,'wb').write(b);print('ok',k,len(b))
