import requests,json
base='https://www.cbioportal.org/api'; out={}
def get(path,params=None):
 r=requests.get(base+path,params=params,timeout=90); r.raise_for_status(); return r.json()
for prof,sl in [('ccle_broad_2019_cna','ccle_broad_2019_cna'),('ccle_broad_2019_rna_seq_mrna','ccle_broad_2019_rna_seq_mrna'),('ccle_broad_2019_rna_seq_mrna_median_all_sample_Zscores','ccle_broad_2019_rna_seq_mrna'),('ccle_broad_2019_protein_quantification','ccle_broad_2019_protein_quantification'),('ccle_broad_2019_protein_quantification_zscores','ccle_broad_2019_protein_quantification'),('ccle_broad_2025_log2CNA','ccle_broad_2025_log2CNA'),('ccle_broad_2025_rna_seq_mrna','ccle_broad_2025_tpm')]:
 try:
  d=get(f'/molecular-profiles/{prof}/molecular-data',{'sampleListId':sl,'entrezGeneId':2064,'projection':'SUMMARY'}); print(prof,len(d),d[:1]); out[prof]=d
 except Exception as e: print('ERR',prof,e); out[prof]=[]
for st,sl in [('ccle_broad_2019','ccle_broad_2019_all'),('ccle_broad_2025','ccle_broad_2025_all')]:
 d=get(f'/studies/{st}/clinical-data',{'sampleListId':sl,'projection':'SUMMARY'}); print(st,'clinical',len(d)); out[st+'_clinical']=d
 d=get(f'/studies/{st}/clinical-attributes'); print(st,'attrs',len(d)); out[st+'_attrs']=d
json.dump(out,open('/app/data/cbioportal_ccle_erbb2.json','w'))
