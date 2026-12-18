import pandas as pd,numpy as np,pysam
from pyliftover import LiftOver
from scipy.stats import chi2,norm,beta
# 1KG GRCh38 panel and alleles
vcf=pysam.VariantFile('/app/analysis/out/1kgp_chr16_SLC5A2_region.vcf.gz')
ref=[]
for rec in vcf:
 if len(rec.ref)!=1 or len(rec.alts)!=1 or len(rec.alts[0])!=1: continue
 g=[]
 ok=True
 for s in rec.samples.values():
  gt=s['GT']
  if gt is None or None in gt:ok=False;break
  g.append(gt[0]+gt[1])
 if ok: ref.append((rec.pos,rec.ref,rec.alts[0],np.array(g,dtype=np.int8),rec.id))
print('1kg usable biallelic',len(ref))
# HF restrict to lifted gene +/-100kb
lo32=LiftOver('/app/analysis/data/hg38ToHg19.over.chain.gz');lo23=LiftOver('/app/analysis/data/hg38ToHg19.over.chain.gz')
# pyliftover only source hg38 chain; get hg19 gene bounds by lifting hg38 coords
h19s=int(lo32.convert_coordinate('chr16',31383122,'-')[0][1]);h19e=int(lo32.convert_coordinate('chr16',31590769,'-')[0][1])
print('gene+100kb hg19',h19s,h19e)
h=pd.read_csv('/app/analysis/data/GCST90654628.tsv',sep='\t',low_memory=False);h=h[(h.chromosome.astype(str)=='16')&(h.base_pair_location>=h19s)&(h.base_pair_location<=h19e)].copy()
# lift hg19->hg38 using forward chain constructed reverse
chain=LiftOver('/app/analysis/data/hg38ToHg19.over.chain.gz')
# implement hg19->hg38 by build from chain text? use UCSC hg19ToHg38
import requests,os
path='/app/analysis/data/hg19ToHg38.over.chain.gz'
if not os.path.exists(path):
 r=requests.get('https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz',timeout=60);r.raise_for_status();open(path,'wb').write(r.content)
lo=LiftOver(path)
def lift(pos):
 x=lo.convert_coordinate('chr16',int(pos),'+');return int(x[0][1]) if x else -1
h['pos38']=h.base_pair_location.map(lift);h=h[h.pos38>=0]
# map reference records by pos+allele set
refmap={}
for r in ref: refmap.setdefault((r[0],frozenset([r[1],r[2]])),r)
keeph=[];keepr=[]
for _,row in h.iterrows():
 r=refmap.get((row.pos38,frozenset([str(row.effect_allele),str(row.other_allele)])))
 if r is not None:keeph.append(row);keepr.append(r)
h=pd.DataFrame(keeph).reset_index(drop=True);rr=keepr
# restrict common variants in reference and valid summary
maf=np.array([min(g.mean()/2,1-g.mean()/2) for _,_,_,g,_ in rr]);z=np.array(h.beta/h.standard_error); keep=(maf>=0.01)&(maf<=0.5)&np.isfinite(z)
rr=[x for x,k in zip(rr,keep) if k];z=z[keep];maf=maf[keep];h=h[keep].reset_index(drop=True)
print('matched HF and reference common',len(z), 'LD panel samples',len(rr[0][3]))
# Standardized genotype matrix m x n and LD
G=np.array([x[3].astype(float) for x in rr]);G-=G.mean(1,keepdims=True);gnorm=np.sqrt((G*G).sum(1));G/=gnorm[:,None];R=G@G.T
# SKAT Q unweighted, lambda null distribution
Q=float(np.sum(z*z)); lam=np.linalg.eigvalsh(R);lam=lam[lam>1e-8];mu=float(lam.sum());var=float(2*np.sum(lam*lam));scale=np.sqrt(var/(2*mu));df=mu/scale;p_liu=float(chi2.sf(Q/scale,df))
# scaled activity Q and report components
print('Q',Q,'eig n',len(lam),'mu',mu,'var',var,'liu_p',p_liu)
print('HF min p',h.p_value.min(),'variant',h.loc[h.p_value.idxmin(),['effect_allele','other_allele','pos38','p_value']].to_dict(),'Bonferroni',min(1,float(h.p_value.min()*len(h))))
print('z max',np.max(np.abs(z)),'z2 p approx',2*norm.sf(np.max(np.abs(z))))
# Monte Carlo exact weighted-chi-square null from genotype LD eigenvalues
rng=np.random.default_rng(20261217);ge=0;simn=200000
for _ in range(20):
 x=rng.chisquare(1,size=(10000,len(lam)));qs=x@lam;ge+=int(np.sum(qs>=Q))
p_mc=(ge+1)/(simn+1);print('MC upper-tail p',p_mc,'exceedances',ge,'sims',simn)
# effective rank and max r2 offdiag
print('rank',np.linalg.matrix_rank(R),'mean_abs_offdiag',float((np.abs(R)-np.eye(len(R))).sum()/(len(R)*(len(R)-1))))
open('/app/analysis/out/slc5a2_gene_region_skat_summary.txt','w').write(f'm={len(z)}\nQ={Q}\nliu_p={p_liu}\nmc_p={p_mc}\nmin_p={h.p_value.min()}\nbonferroni={min(1,float(h.p_value.min()*len(h)))}\n')
# save matched assay table
h[['base_pair_location','pos38','effect_allele','other_allele','beta','standard_error','p_value']].to_csv('/app/analysis/out/slc5a2_hfref_gene_region_matched.tsv',sep='\t',index=False)
