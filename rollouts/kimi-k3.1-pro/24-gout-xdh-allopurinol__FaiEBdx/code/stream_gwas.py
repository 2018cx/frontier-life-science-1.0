import subprocess,urllib.request,gzip,csv,sys,shutil
items=[('urate_WES','https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90025001-GCST90026000/GCST90025965/bolt_460K_selfRepWhite.biochemistry_Urate_v2.WES.stats.gz?download=1',2,31557187,31637581)]
for label,url,chrom,start,end in items:
 print('START',label,flush=True)
 p=subprocess.Popen(['curl','-L','-s','--max-time','260','--retry','1',url],stdout=subprocess.PIPE)
 f=gzip.GzipFile(fileobj=p.stdout)
 t=open('/app/analysis/tables/'+label+'_XDH.tsv','w')
 header=f.readline();t.write(header.decode())
 print('header',header,flush=True)
 n=0;rows=0
 for line in f:
  v=line.decode().rstrip().split('\t');n+=1
  if v[1]==str(chrom) and start-500000<=int(v[2])<=end+500000:
   rows+=1;t.write(line)
 print('scanned',n,'rows kept',rows,'exit',p.wait(),flush=True)
 t.close()
