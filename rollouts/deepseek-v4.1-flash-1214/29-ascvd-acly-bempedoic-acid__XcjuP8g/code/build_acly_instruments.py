import sys,json,time,requests,math; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
rows=[]
with open('/app/data/raw/gtex_artery_coronary_acly.tsv') as f:
 hdr=f.readline().rstrip().split('\t')
 for line in f: rows.append(dict(zip(hdr,line.rstrip().split('\t'))))
# Query common SNP/simple locus info from UCSC for reference alleles
h38=requests.get('https://api.genome.ucsc.edu/getData/track',params={'genome':'hg38','track':'dbSnp153Common','chrom':'chr17','start':41850000,'end':41950000},timeout=60).json()['dbSnp153Common']
common={x['name']:x for x in h38 if x.get('class')=='snv' and x.get('altCount')==1}
# Candidate unique eQTL signals (exclude same-variant duplicates), >100kb apart and pairwise r2<0.1, then include common variants near gene if needed.
cands=sorted(rows,key=lambda d:float(d['pvalue']))
selected=[]
pop='1000GENOMES:phase_3:CEU'
for d in cands:
 rs=d['rsid']
 if rs not in common: continue
 if float(d['maf'])<0.03 or float(d['se'])<=0: continue
 # exact duplicate positions
 if any(abs(int(d['position'])-int(s['position']))<10000 for s in selected): continue
 ok=True; ldcheck=[]
 for s in selected:
  try:
   r=requests.get(f'https://rest.ensembl.org/ld/human/pairwise/{rs}/{s["rsid"]}',params={'population_name':pop,'content-type':'application/json'},timeout=30)
   if r.status_code==200:
    z=r.json(); r2=float(z[0]['r2']) if z else 0; ldcheck.append((s['rsid'],r2))
    if r2>=0.1: ok=False
   else:
    # conservative: infer from distance if LD unavailable
    if abs(int(d['position'])-int(s['position']))<100000: ok=False
  except Exception:
   if abs(int(d['position'])-int(s['position']))<100000: ok=False
 print(rs,d['position'],d['pvalue'],'ld',ldcheck,'keep',ok)
 if ok: selected.append(d)
 if len(selected)>=8: break
print('n selected',len(selected))
open('/app/data/raw/acly_eqtl_instruments_candidate.json','w').write(json.dumps(selected,indent=2))
