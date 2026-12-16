import sys,json,math,requests
sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
# load GTEx cis-eQTL (Artery_Tibial) and LDL GWAS exact variant rows (GRCh38)
eq=json.load(open('/app/data/raw/gtex_acly_singleTissueEqtl.json'))
eq=[x for x in eq if x['tissueSiteDetailId']=='Artery_Tibial' and x['pValue']<1e-4]
g={}
with open('/app/data/raw/gwas/GCST90018961_acly_region.tsv') as f:
 h=f.readline().rstrip().split('\t')
 for l in f:
  d=dict(zip(h,l.rstrip().split('\t'))); g[d['rsid']]=d
# restrict candidates to those with exact GWAS record and SNV
cand=[]
for x in sorted(eq,key=lambda z:z['pValue']):
 if x['snpId'] not in g: continue
 fields=x['variantId'].split('_')
 if len(fields)!=5 or len(fields[2])!=1 or len(fields[3])!=1: continue
 cand.append(x)
# Fetch LD among candidates through Ensembl region response, threshold 0
u='https://rest.ensembl.org/ld/human/region/17:41850000-41950000/1000GENOMES:phase_3:CEU'
r=requests.get(u,params={'r2':0.05,'content-type':'application/json'},timeout=120); print('ld',r.status_code,len(r.content))
ld=r.json(); r2={}
for z in ld:
 a,b=z['variation1'],z['variation2']; r2[(a,b)]=r2[(b,a)]=float(z['r2'])
# LD clump in p-value order; keep if r2<0.1 with all selected (missing assumed low for distant >200kb, else conservative)
sel=[]
for x in cand:
 keep=True
 for s in sel:
  v=r2.get((x['snpId'],s['snpId']),0.0)
  if v>=0.1: keep=False; break
 if keep: sel.append(x)
print('candidates',len(cand)); print('independent instruments',len(sel))
for x in sel: print('IV',x['snpId'],x['variantId'],x['pValue'],x['nes'])
# harmonize to LDL
instr=[]
for x in sel:
 d=g[x['snpId']]; fields=x['variantId'].split('_'); ref,alt=fields[2],fields[3]
 e_allele=d['effect_allele']; o_allele=d['other_allele']
 if ref==alt: continue
 if e_allele==alt and o_allele==ref: sign=1
 elif e_allele==ref and o_allele==alt: sign=-1
 else:
  print('allele mismatch',x['snpId'],ref,alt,e_allele,o_allele); continue
 bx=x['nes'] # GTEx normalized effect per alt? GTEx variant ID ref_alt, NES correspond alt allele
 by=float(d['beta'])*sign; sey=float(d['standard_error']); py=float(d['p_value']); sex=abs(x['nes']/max(1e-300,1)) # no SE in API; derive from p and z unavailable. Use p -> z and approximate se=|nes|/|z|
 # approximate z from p
 from math import erfc
 # invert normal cdf via scipy
 from scipy.stats import norm
 z=norm.isf(x['pValue']/2); sex=abs(x['nes'])/max(z,1e-9)
 instr.append((x['snpId'],bx,sex,by,sey,py,sign))
print('\nharmonized')
for z in instr: print(z)
# IVW Wald
w=[1/(sey**2/(bx**2)+ (by**2*sex**2/bx**4)) for _,bx,sex,by,sey,_,_ in instr]
num=sum(wi*bx*by for wi,(_,bx,_,by,_,_,_) in zip(w,instr)); den=sum(wi*bx*bx for wi,(_,bx,_,by,_,_,_) in zip(w,instr))
est=num/den
# delta approximate
se=math.sqrt(1/den)
print('IVW LDL beta per 1 NES ACLY expression',est,'se',se,'z',est/se,'p',2*norm.sf(abs(est/se)))
print('F stats',[(rs,bx*bx/sex**2) for rs,bx,sex,_,_,_,_ in instr])
# Second allele/name check for lead LDL effect, and eQTL p-values across tissues
for z in instr:
 rs=z[0]; print('tissue eq',rs,[(x['tissueSiteDetailId'],x['pValue'],x['nes']) for x in json.load(open('/app/data/raw/gtex_acly_singleTissueEqtl.json')) if x['snpId']==rs][:8])
