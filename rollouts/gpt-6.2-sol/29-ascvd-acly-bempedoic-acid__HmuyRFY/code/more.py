import requests,concurrent.futures,json,gzip
root='https://storage.googleapis.com/storage/v1/b/finngen-public-data-r12/o'
bucket='https://storage.googleapis.com/finngen-public-data-r12/'
U={'fin_cadlist':(root,{'prefix':'summary_stats/release/finngen_R12_I9_COR','maxResults':35}),'fin_chdlist':(root,{'prefix':'summary_stats/release/finngen_R12_I9_CHD','maxResults':20}),'fin_lab':(root,{'prefix':'lab_values/','maxResults':25}),'fin_pheno':(bucket+'finngen_R12_pheno_n.tsv',{}),'fin_readme':(bucket+'summary_stats/finngen_R12_summary_stats_readme.txt',{}),'GRCh37':('https://grch37.rest.ensembl.org/lookup/symbol/human/ACLY',{'content-type':'application/json'}),'W1K':('https://files.rcsb.org/ligands/download/W1K_ideal.sdf',{}),'ldl2013':('https://csg.sph.umich.edu/abecasis/public/lipids2013/jointGwasMc_LDL.txt.gz',{}),'chain':('https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz',{}),'q5b':('https://files.rcsb.org/ligands/download/Q5B_ideal.sdf',{}),'gtexdoc':('https://gtexportal.org/api/v2/openapi.json',{}),'hpaACLYt':('https://www.proteinatlas.org/ENSG00000131473-ACLY/tissue',{}),'trial':('https://clinicaltrials.gov/api/v2/studies/NCT02993406',{})}
def f(t):
 k,(u,q)=t
 try:
  r=requests.get(u,params=q,timeout=18,stream=True);print(k,r.status_code,r.headers.get('content-length'),flush=True);r.raise_for_status()
  with open('data/raw/'+k,'wb') as fo:
   for x in r.iter_content(2**20): fo.write(x)
 except Exception as e:print(k,str(e),flush=True)
with concurrent.futures.ThreadPoolExecutor(18) as e:list(e.map(f,U.items()))
