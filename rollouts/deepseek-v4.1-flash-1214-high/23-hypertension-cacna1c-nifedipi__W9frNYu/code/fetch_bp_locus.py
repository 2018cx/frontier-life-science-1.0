import gzip, requests, csv, sys, time
url='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006624/Evangelou_30224653_SBP.txt.gz'
out='/app/analysis/raw/GCST006624_SBP_CACNA1C_locus.tsv'
for attempt in range(5):
    try:
        r=requests.get(url,stream=True,timeout=(20,120))
        r.raise_for_status()
        r.raw.decode_content=False
        break
    except Exception as e:
        print('retry',attempt,e,file=sys.stderr); time.sleep(2)
else: raise SystemExit('download failed')
f=gzip.GzipFile(fileobj=r.raw)
reader=f
header=next(reader).decode().rstrip().split()
print('header',header)
n=kept=0
with open(out,'w',newline='') as o:
    o.write('\t'.join(header)+'\n')
    for line in reader:
        n+=1
        p=line.split()
        try:
            chrom,pos,_=p[0].decode().split(':',2)
            pos=int(pos)
        except: continue
        if chrom=='12' and 2079952-500000 <= pos <= 2802108+500000:
            o.write('\t'.join(x.decode(errors='replace') for x in p)+'\n'); kept+=1
print('scanned',n,'kept',kept,'output',out)
