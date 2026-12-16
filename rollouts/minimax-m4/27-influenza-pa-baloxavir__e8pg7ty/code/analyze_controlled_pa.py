#!/usr/bin/env python3
import json,re,os,math
import numpy as np,pandas as pd
from scipy.stats import fisher_exact
from Bio.Seq import Seq
study='PRJNA1416403'; pdir=f'ena/{study}/pileup_nondrug3'
rows=json.load(open(f'ena/metadata/{study}_read_runs.json'))
meta=[]
for r in rows:
 t=r['experiment_title'].replace('Illumina MiSeq sequencing: ','')
 m=re.match(r'(Control|Baloxavir|Oseltamivir|Favipiravir|Amantadine).*?(Brain|Lung) Replicate ([IVX]+)',t)
 meta.append(dict(run=r['run_accession'],drug=m.group(1),tissue=m.group(2),replicate=m.group(3),title=t))
meta=pd.DataFrame(meta)
ref=''.join(x.strip() for x in open(f'ena/{study}/nondrug_consensus4.fasta') if not x.startswith('>'))
covered=set(json.load(open(f'ena/{study}/nondrug_consensus4.fasta.json'))['covered_positions'])
start=ref.find('ATG',15); assert start>=0
assert len(ref[start:start+3*716])==3*716
refaa=str(Seq(ref[start:start+3*716]).translate()); assert len(refaa)==716 and refaa.startswith('MEDFVRQCFN')
# load counts
C={}
for run in meta.run:
 p=pd.read_csv(f'{pdir}/{run}.pileup.tsv',sep='\t'); C[run]=p[['A','C','G','T']].values.astype(np.int64)
# long alt table
out=[]
for i,rb in enumerate(ref):
 if i+1 not in covered: continue
 for bi,b in enumerate('ACGT'):
  if b==rb:continue
  rec={'pos':i+1,'ref':rb,'alt':b}
  for _,m in meta.iterrows():
   c=C[m.run][i];d=int(c.sum());rec[f'{m.run}_count']=int(c[bi]);rec[f'{m.run}_depth']=d;rec[f'{m.run}_frac']=float(c[bi]/d) if d else np.nan
  out.append(rec)
v=pd.DataFrame(out)
# annotate coding consequence
ann=[]
for _,r in v.iterrows():
 p=int(r.pos)-1; rel=p-start
 if rel<0 or rel>=3*716:ann.append((None,None,None,'noncoding'));continue
 codpos=rel//3; frame=rel%3
 cod=list(ref[start+codpos*3:start+codpos*3+3]);cod[frame]=r.alt;altcod=''.join(cod)
 aaref=refaa[codpos];aaalt=str(Seq(altcod).translate())
 ann.append((codpos+1,aaref,aaalt,'synonymous' if aaref==aaalt else 'missense'))
v[['aa_pos','aa_ref','aa_alt','consequence']]=pd.DataFrame(ann,index=v.index)
# group summaries
for drug in meta.drug.unique():
 runs=meta.loc[meta.drug==drug,'run'].tolist()
 cnt=v[[f'{r}_count' for r in runs]].sum(1);dep=v[[f'{r}_depth' for r in runs]].sum(1)
 v[f'{drug}_count']=cnt;v[f'{drug}_depth']=dep;v[f'{drug}_frac']=cnt/dep.replace(0,np.nan)
# tissue-matched baloxavir-control fisher and replicate detection
for tissue in ['Brain','Lung']:
 bruns=meta[(meta.drug=='Baloxavir')&(meta.tissue==tissue)].run.tolist();cruns=meta[(meta.drug=='Control')&(meta.tissue==tissue)].run.tolist()
 bc=v[[f'{r}_count' for r in bruns]].sum(1);bd=v[[f'{r}_depth' for r in bruns]].sum(1)
 cc=v[[f'{r}_count' for r in cruns]].sum(1);cd=v[[f'{r}_depth' for r in cruns]].sum(1)
 pvals=[]
 for a,b,c,d in zip(bc,bd,cc,cd):
  pvals.append(fisher_exact([[a,b-a],[c,d-c]])[1] if min(b,d)>0 else 1.0)
 v[f'{tissue}_baloxavir_frac']=bc/bd.replace(0,np.nan);v[f'{tissue}_control_frac']=cc/cd.replace(0,np.nan);v[f'{tissue}_fisher_p']=pvals
 v[f'{tissue}_baloxavir_samples_ge1pct']=sum((v[f'{r}_frac']>=.01)&(v[f'{r}_count']>=10) for r in bruns)
 v[f'{tissue}_control_samples_ge1pct']=sum((v[f'{r}_frac']>=.01)&(v[f'{r}_count']>=10) for r in cruns)
# all non-baloxavir specificity
nonruns=meta[meta.drug!='Baloxavir'].run.tolist();bruns_all=meta[meta.drug=='Baloxavir'].run.tolist()
v['Baloxavir_samples_ge1pct']=sum((v[f'{r}_frac']>=.01)&(v[f'{r}_count']>=10) for r in bruns_all)
v['NonBaloxavir_samples_ge1pct']=sum((v[f'{r}_frac']>=.01)&(v[f'{r}_count']>=10) for r in nonruns)
# BH on all tissue tests
for tissue in ['Brain','Lung']:
 p=v[f'{tissue}_fisher_p'].fillna(1).values;order=np.argsort(p);q=np.empty_like(p);q[order]=np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1];v[f'{tissue}_fisher_q']=np.minimum(q,1)
v.to_csv(f'ena/{study}/all_alt_frequencies.tsv.gz',sep='\t',index=False,compression='gzip')
# candidate screen: depth >=100 each pooled, coding, >=2 treated samples at 1%, absent controls at 1%
cand=v[(v.consequence!='noncoding')]
for tissue in ['Brain','Lung']:
 x=cand[(cand[f'{tissue}_baloxavir_depth' if f'{tissue}_baloxavir_depth' in cand else f'{tissue}_baloxavir_frac'].notna())]
 # recompute depths from fractions and counts
 bruns=meta[(meta.drug=='Baloxavir')&(meta.tissue==tissue)].run.tolist();cruns=meta[(meta.drug=='Control')&(meta.tissue==tissue)].run.tolist()
 bd=v[[f'{r}_depth' for r in bruns]].sum(1);cd=v[[f'{r}_depth' for r in cruns]].sum(1)
 x=v[(v.consequence!='noncoding')&(bd>=100)&(cd>=100)&(v[f'{tissue}_baloxavir_samples_ge1pct']>=2)&(v[f'{tissue}_control_samples_ge1pct']==0)&(v['NonBaloxavir_samples_ge1pct']==0)]
 print('\nCANDIDATES',tissue,len(x))
 print(x[['pos','ref','alt','aa_pos','aa_ref','aa_alt','consequence',f'{tissue}_baloxavir_frac',f'{tissue}_control_frac',f'{tissue}_fisher_p',f'{tissue}_fisher_q',f'{tissue}_baloxavir_samples_ge1pct',f'{tissue}_control_samples_ge1pct']].sort_values(f'{tissue}_fisher_p').head(50).to_string(index=False))
# all high-frequency treated variants regardless controls
print('\nBaloxavir variants >=5% in any sample, depth>=100')
bruns=meta[meta.drug=='Baloxavir'].run.tolist()
mask=False
for r in bruns: mask=mask|((v[f'{r}_frac']>=.05)&(v[f'{r}_depth']>=100)&(v[f'{r}_count']>=20))
x=v[mask & (v.consequence!='noncoding')]
print(x[['pos','ref','alt','aa_pos','aa_ref','aa_alt','consequence']+[f'{r}_frac' for r in bruns]].to_string(index=False))
meta.to_csv(f'ena/{study}/sample_metadata.tsv',sep='\t',index=False)
print('\nstart',start+1,'refaa',refaa[:50])
