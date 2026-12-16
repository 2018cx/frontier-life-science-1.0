import sys,subprocess,time,os,gzip
sys.path.insert(0,'/app/analysis');import dnsfix
ip=dnsfix._query('ftp.ncbi.nlm.nih.gov')[0]
outdir='/app/data/raw/magnet_GSE141910';os.makedirs(outdir,exist_ok=True)
for line in open('/tmp/magnet_more.tsv'):
 lab,f=line.rstrip().split('\t');out=outdir+'/'+f
 if os.path.exists(out) and os.path.getsize(out)>100000:
  try:gzip.open(out,'rb').read(1);continue
  except:pass
 gsm=f.split('_')[0];d=gsm[:7]+'nnn';url=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/{d}/{gsm}/suppl/{f}'
 for a in range(5):
  p=subprocess.run(['curl','-sS','--fail','--connect-timeout','10','--max-time','45','--resolve',f'ftp.ncbi.nlm.nih.gov:443:{ip}',url,'-o',out])
  if p.returncode==0 and os.path.exists(out) and os.path.getsize(out)>100000:
   print('ok',f,flush=True);break
  time.sleep(1)
print('done files',len(os.listdir(outdir)))
