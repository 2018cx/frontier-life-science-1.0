import sys,requests,json,gzip,math,statistics; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
# Fetch 1000G CEU LD pairs in ACLY body and CAD window (GRCh37); map eQTL and CAD SNP variants via pos/ref/alt when available.
# Get GTEx ACLY cis-eQTL associations over API for all variants; select variants also present in CAD GWAS region table (mapped by exact alleles)
eq=json.load(open('/app/data/raw/gtex_acly_singleTissueEqtl.json'))
# Use Artery_Tibial as primary tissue (strongest artery signal)
eqt=[x for x in eq if x['tissueSiteDetailId']=='Artery_Tibial']
# Load CAD GWAS rows in ACLY region (GRCh37; gene coordinates in GRCh37 ~40023000-40087000)
cad=[]
with gzip.open('/app/data/raw/gwas/GCST90081466.tsv.gz','rt') as f:
 h=f.readline().rstrip().split('\t')
 for line in f:
  d=dict(zip(h,line.rstrip().split('\t')))
  if d.get('chromosome')=='17' and 40020000<=int(d['base_pair_location'])<=40090000: cad.append(d)
print('eqt',len(eqt),'cad region',len(cad))
# fetch LD pairs from Ensembl GRCh37 region, variants in strong LD r2>=0.8
ldu='https://grch37.rest.ensembl.org/ld/human/region/17:40020000-40090000/1000GENOMES:phase_3:CEU'
r=requests.get(ldu,params={'r2':0.8,'content-type':'application/json'},timeout=120); ld=r.json(); print('ldpairs',len(ld)); open('/app/data/raw/ensembl_ld_acly_grch37_r2_0.8.json','w').write(json.dumps(ld))
# Map GTEx Artery_Tibial lead SNP(s) to CAD via LD proxies and see best CAD association
leads=sorted(eqt,key=lambda z:z['pValue'])[:10]
# compare rsID if CAD Name has rsID or positional via Ensembl mapping; fetch Ensembl variants for CAD SNP rsid? CAD file Name is chr:pos:ref:alt no rsid.
# Build mapping of CAD rows rsids using Ensembl overlap? Instead use dbSNP REST variation at pos? Query region variation list gives rsids+alleles; use UCSC dbSnp153Common hg19.
com=requests.get('https://api.genome.ucsc.edu/getData/track',params={'genome':'hg19','track':'dbSnp153Common','chrom':'chr17','start':40020000,'end':40090000},timeout=60).json()['dbSnp153Common']
rsmap={}
for v in com:
 if v.get('class')=='snv': rsmap[(v['chromStart']+1,v.get('ref'),tuple((v.get('alts') or '').rstrip(',').split(',')))]=v['name']
cad_by_rs={}
for d in cad:
 pos=int(d['base_pair_location']); ref=d['other_allele']; alt=d['effect_allele']
 # locate rs from common snp exact
 for v in com:
  if v['chromStart']+1==pos and v.get('ref')==ref and alt in (v.get('alts') or '').split(','): cad_by_rs[v['name']]=d; break
print('cad mapped rs',len(cad_by_rs))
# Build LD adjacency among lead and CAD SNP rs
leadrs=[x['snpId'] for x in leads]
print('leads',[(x['snpId'],x['pValue'],x['nes'],x['pos']) for x in leads])
for rs in leadrs:
 prox=[]
 for x in ld:
  if x['variation1']==rs or x['variation2']==rs:
   other=x['variation2'] if x['variation1']==rs else x['variation1']
   if other in cad_by_rs: prox.append((float(x['r2']),other,cad_by_rs[other]))
 print('lead',rs,'cad proxies',len(prox), sorted([(r,o,d['odds_ratio'],d['p_value']) for r,o,d in prox],reverse=True)[:5])
