import requests, pathlib, json
out=pathlib.Path('/app/analysis/data'); out.mkdir(exist_ok=True)
studies={
 'brca_tcga_pan_can_atlas_2018':{
   'rna':'brca_tcga_pan_can_atlas_2018_rna_seq_v2_mrna',
   'cna':'brca_tcga_pan_can_atlas_2018_log2CNA',
   'gistic':'brca_tcga_pan_can_atlas_2018_gistic',
   'mut':'brca_tcga_pan_can_atlas_2018_mutations'},
 'brca_tcga_gdc':{'rna':'brca_tcga_gdc_mrna_seq_tpm','cna':'brca_tcga_gdc_cna','mut':'brca_tcga_gdc_mutations'},
 'brca_metabric':{'rna':'brca_metabric_mrna','cna':'brca_metabric_cna','mut':'brca_metabric_mutations'}
}
genes=[10419,2099,5925,595,1019,1021,4507,1029,79084,1874,4609]
base='https://www.cbioportal.org/api'
for study, profs in studies.items():
 print('\nSTUDY',study,flush=True)
 p=out/f'{study}_clinical.json'
 if not p.exists():
  r=requests.get(f'{base}/studies/{study}/clinical-data',params={'projection':'SUMMARY'},timeout=120);r.raise_for_status();p.write_bytes(r.content)
 for typ,prof in profs.items():
  if typ=='mut':continue
  p=out/f'{study}_{typ}.json'
  if p.exists(): print('have',p.name,p.stat().st_size);continue
  if typ in ('cna','gistic'):
   r=requests.post(f'{base}/molecular-profiles/{prof}/molecular-data/fetch',json={'entrezGeneIds':[5925],'sampleListId':prof},timeout=120)
  else:
   r=requests.post(f'{base}/molecular-profiles/{prof}/molecular-data/fetch',json={'entrezGeneIds':genes,'sampleListId':prof},timeout=120)
  print(typ,r.status_code,len(r.content))
  if r.status_code==200:p.write_bytes(r.content)
