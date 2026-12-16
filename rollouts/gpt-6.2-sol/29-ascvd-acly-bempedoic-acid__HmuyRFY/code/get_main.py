import requests,concurrent.futures,json,os
P='https://gtexportal.org/api/v2/'
root='https://storage.googleapis.com/storage/v1/b/finngen-public-data-r12/o'
nih='https://ftp.ncbi.nlm.nih.gov/1000genomes/ftp/release/20130502/'
vcf='ALL.chr17.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz'
U={'fin_prefix':(root,{'prefix':'summary','maxResults':7}),'fin_prefix2':(root,{'prefix':'finngen','maxResults':5}),'fin_prefix3':(root,{'prefix':'sumstats','maxResults':5}),'fin_prefix4':(root,{'delimiter':'/','maxResults':30}), 'panel2':(nih+'integrated_call_samples_v3.20130502.ALL.panel',{}),'chr17.tbi':(nih+vcf+'.tbi',{}), 'aco':('https://files.rcsb.org/ligands/download/ACO_ideal.sdf',{}),'coa':('https://files.rcsb.org/ligands/download/COA_ideal.sdf',{}),'parent':('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/10472693/SDF',{}),'hpafat':('https://www.proteinatlas.org/ENSG00000140284-SLC27A2/tissue',{})}
base='https://csg.sph.umich.edu/willer/public/glgc-lipids2021/results/ancestry_specific/'
for k,p in [('ldleur','LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz'),('ldlnonfin','nonFinnish_only_LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz')]:U[k]=(base+p,{})
for k,g in [('ACLY','ENSG00000131473.16'),('SLC27A2','ENSG00000140284.10')]:
 for pe,pp in [('gtmed',{}),('gtsamples',{'tissueSiteDetailId':['Liver','Muscle_Skeletal','Artery_Aorta','Artery_Coronary','Kidney_Cortex','Adipose_Subcutaneous','Heart_Left_Ventricle']})]:
  U[k+'_'+pe]=(P+'expression/'+('medianGeneExpression' if pe=='gtmed' else 'geneExpression'),{'gencodeId':g,'datasetId':'gtex_v8',**pp})
 U[k+'_eqtl']=(P+'association/singleTissueEqtl',{'gencodeId':g,'datasetId':'gtex_v8','tissueSiteDetailId':'Liver','itemsPerPage':1000})
def f(t):
 k,(u,q)=t
 try:
  with requests.get(u,params=q,timeout=35,stream=True) as r:
   print(k,r.status_code,r.headers.get('Content-Length'),r.url,flush=True);r.raise_for_status()
   with open('data/raw/'+k+'.tmp','wb') as out:
    for cc in r.iter_content(1024*1024):out.write(cc)
   os.rename('data/raw/'+k+'.tmp','data/raw/'+k)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(20) as ex:list(ex.map(f,U.items()))
