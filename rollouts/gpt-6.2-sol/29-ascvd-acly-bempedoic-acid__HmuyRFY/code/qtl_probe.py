import requests,concurrent.futures,json
P='https://gtexportal.org/api/v2/'; E='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/'
U={
'GT_files':(P+'dataset/fileList',{'datasetId':'gtex_v8'}),
'GT_downloads':(P+'dataset/openAccessFilesMetadata',{'datasetId':'gtex_v8'}),
'GT_all_eqtl':(P+'association/singleTissueEqtl',{'gencodeId':'ENSG00000131473.16','datasetId':'gtex_v8','itemsPerPage':200}),
'GT_sqtl_liv':(P+'association/singleTissueSqtl',{'gencodeId':'ENSG00000131473.16','tissueSiteDetailId':'Liver','datasetId':'gtex_v8','itemsPerPage':500}),
'EQTLftp':(E,{}),'EQTLmeta':('https://www.ebi.ac.uk/eqtl/api/v2/studies',{}),
'GTliverq':('https://storage.googleapis.com/gtex_analysis_v8/single_tissue_qtl_data/GTEx_Analysis_v8_eQTL_all_associations/Liver.allpairs.txt.gz',{}),
'GTliverq2':('https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL_all_associations/Liver.allpairs.txt.gz',{}),
'GTbf':('https://github.com/broadinstitute/gtex-pipeline',{}),
'9r90val':('https://files.rcsb.org/pub/pdb/validation_reports/r9/9r90/9r90_validation.xml.gz',{}),
}
def f(i):
 k,(u,q)=i
 try:
  r=requests.get(u,params=q,timeout=14,stream=True);print(k,r.status_code,r.headers.get('Content-Length'),flush=True)
  if r.ok and not k.startswith('GTliver'): open('data/raw/'+k,'wb').write(r.content)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(15) as e:list(e.map(f,U.items()))
