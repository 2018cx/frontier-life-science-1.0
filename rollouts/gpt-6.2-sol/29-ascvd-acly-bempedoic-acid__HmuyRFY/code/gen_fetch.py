import requests,concurrent.futures,os
base='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/'
U={
'ldldir':'https://csg.sph.umich.edu/willer/public/glgc-lipids2021/results/ancestry_specific/',
'cad2015':'https://www.cardiogramplusc4d.org/wp-content/uploads/2025/05/cardiogramplusc4d_1000genomes.zip',
'oldcad':'https://www.cardiogramplusc4d.org/downloads/2015_CAD_META_GWAS.zip',
'fin_doc':'https://finngen.gitbook.io/documentation/data-download',
'finlist':'https://storage.googleapis.com/storage/v1/b/finngen-public-data-r12/o?maxResults=12',
'cat2':'https://www.ebi.ac.uk/gwas/studies/GCST90132314',
'catldl':'https://www.ebi.ac.uk/gwas/studies/GCST90002412',
'cadftp2':base+'GCST90132001-GCST90133000/GCST90132314/',
'ldlftp2':base+'GCST90002001-GCST90003000/GCST90002412/',
'ldlvan':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90002001-GCST90003000/GCST90002412/GCST90002412_buildGRCh37.tsv.gz',
'ldlharm':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90002001-GCST90003000/GCST90002412/harmonised/GCST90002412.h.tsv.gz',
'dbsnp':'https://rest.ensembl.org/variation/human/rs34349578?content-type=application/json',
'vcf':'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr17.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi',
'panel':'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel',
'ldlref':'https://csg.sph.umich.edu/willer/public/lipids2013/',
}
def f(t):
 k,u=t
 try:
  r=requests.get(u,timeout=9,stream=True,headers={'Range':'bytes=0-250000'} if k in {'ldlvan','ldlharm','cad2015','oldcad'} else {}); print(k,r.status_code,r.headers.get('content-type'),r.headers.get('Content-Range'),r.url,flush=True)
  if r.ok:
   if k not in {'ldlvan','ldlharm','cad2015','oldcad'}:open('data/raw/'+k,'wb').write(r.content)
   else: print(k,next(r.iter_content(64))[:16],flush=True)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(20) as ex:list(ex.map(f,U.items()))
