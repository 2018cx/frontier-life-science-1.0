import sys,requests,io,csv,json,concurrent.futures
from pathlib import Path
A=Path(__file__).parent
select=['ERBB2','GRB7','STARD3','PGAP3','MIEN1','CDK12','PSMD3','MED1','ERBB3','EGFR','ERBB4','RPA3','POLR2D','GAPDH','AAVS1','CDK4','ESR1','PIK3CA','KRAS','ACTB','ABCB1','CDH1','KRT19','RPL7','HPRT1']
files={k:v for k,v in [('crispr',51064667),('uncorrected',51064880),('models',51065297),('expr',51065489),('cn',51065765),('screenmap',51065159),('guidemap',51063575),('rawcounts',51064568),('segments',51065333),('profiles',51065726)]}
def run(k):
 with requests.get(f'https://api.figshare.com/v2/file/download/{files[k]}',stream=True,timeout=(20,90)) as r:
  print(k,r.status_code,r.headers.get('Content-Length'),flush=True);r.raise_for_status()
  r.raw.decode_content=True
  inp=csv.reader(io.TextIOWrapper(r.raw,encoding='utf-8-sig',newline=''))
  h=next(inp); print(k,len(h),h[:8],flush=True)
  if k in ('crispr','uncorrected','expr','cn'):
   idx=[i for i,x in enumerate(h) if x.split(' (')[0] in select or i==0 or x in ('ModelID','ProfileID','IsDefaultEntry','ModelConditionID','SequencingID')]
  elif k=='rawcounts':
   # Guide IDs are sequence strings in this table. Read the previously extracted guide annotation.
   gm=list(csv.DictReader(open(A/'dep_guidemap.csv')))
   seqs={g['sgRNA'] for g in gm}
   if not set(h)&seqs: raise ValueError('No guide columns matched')
   idx=[i for i,x in enumerate(h) if i==0 or x in seqs]
  else: idx=list(range(len(h)))
  n=0
  with open(A/f'dep_{k}.csv','w',newline='') as f:
   w=csv.writer(f); w.writerow([h[i] for i in idx]);
   for row in inp:
    if k=='guidemap' and not any(v in select or v.split(' (')[0] in select for v in row):continue
    if k=='segments' and not (('17' in row or 'chr17' in row) or ('Chromosome' not in h and 'chrom' not in h)):continue
    w.writerow([row[i] for i in idx]);n+=1
  print(k,n,[h[i] for i in idx][:50],flush=True)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor() as e: list(e.map(run,sys.argv[1:]))
