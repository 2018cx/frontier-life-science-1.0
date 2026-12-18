import requests,json,os
base='https://www.cbioportal.org/api'
headers={'Accept':'application/json'}
def get(path,params=None):
 r=requests.get(base+path,params=params,timeout=90)
 r.raise_for_status(); return r.json()
out={}
for st,prof,sl in [
 ('brca_tcga_gdc','brca_tcga_gdc_cna','brca_tcga_gdc_cna'),
 ('brca_tcga_gdc','brca_tcga_gdc_mrna_seq_tpm','brca_tcga_gdc_tpm'),
 ('brca_tcga_gdc','brca_tcga_gdc_mrna_seq_tpm_Zscores','brca_tcga_gdc_tpm')]:
 # get via fetch molecular data GET
 url=f'/molecular-profiles/{prof}/molecular-data'
 d=get(url,{'sampleListId':sl,'entrezGeneId':2064,'projection':'SUMMARY'})
 print(st,prof,len(d),d[:2])
 out[prof]=d
# pan cancer protein / RPPA
for prof,sl in [
 ('brca_tcga_pan_can_atlas_2018_rppa','brca_tcga_pan_can_atlas_2018_rppa'),
 ('brca_tcga_pan_can_atlas_2018_rppa_Zscores','brca_tcga_pan_can_atlas_2018_rppa'),
 ('brca_tcga_pan_can_atlas_2018_protein_quantification','brca_tcga_pan_can_atlas_2018_protein_quantification'),
 ('brca_tcga_pan_can_atlas_2018_gistic','brca_tcga_pan_can_atlas_2018_cna'),
 ('brca_tcga_pan_can_atlas_2018_log2CNA','brca_tcga_pan_can_atlas_2018_log2CNA'),
 ('brca_tcga_pan_can_atlas_2018_rna_seq_v2_mrna','brca_tcga_pan_can_atlas_2018_rna_seq_v2_mrna')]:
 # rppa may be by gene?
 try:
  d=get(f'/molecular-profiles/{prof}/molecular-data',{'sampleListId':sl,'entrezGeneId':2064,'projection':'SUMMARY'})
 except Exception as e:
  print('ERR',prof,e); d=[]
 print(prof,len(d),d[:1]); out[prof]=d
# clinical relevant fields
st='brca_tcga_gdc'; sl='brca_tcga_gdc_all'
d=get(f'/studies/{st}/clinical-data',{'sampleListId':sl,'projection':'SUMMARY'})
out['clinical_gdc']=d
# pan can clinical
st='brca_tcga_pan_can_atlas_2018'; sl='brca_tcga_pan_can_atlas_2018_all'
d=get(f'/studies/{st}/clinical-data',{'sampleListId':sl,'projection':'SUMMARY'})
out['clinical_pan']=d
json.dump(out,open('/app/data/cbioportal_erbb2_tcga.json','w'))
