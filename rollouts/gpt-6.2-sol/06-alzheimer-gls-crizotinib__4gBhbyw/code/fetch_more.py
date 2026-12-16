from fetch import fetch
import concurrent.futures,requests
pairs=[]
for a in ('701','927'):
 for line in open('data/raw/lin'+a+'.soft'):
  if line.startswith('!Series_supplementary_file'):
   u=line.strip().split(' = ')[1].replace('ftp://','https://'); fn=u.split('/')[-1];
   if any(x in fn for x in ('sig_info','pert_info','gene_info')):
    pairs.append((fn,u))
   if 'Level5_' in fn: print(fn, requests.head(u,timeout=20).headers)
pairs += [('gpl10558.gz','https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz'),('gpl570.gz','https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz')]
with concurrent.futures.ThreadPoolExecutor() as pool: list(pool.map(fetch,pairs))
