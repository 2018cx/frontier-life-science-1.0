import pandas as pd,numpy as np,json,glob
from pyliftover import LiftOver
from scipy.stats import norm
lo=LiftOver('chain.gz'); fg=pd.read_csv('fg.part.tsv',sep='\t');uk=pd.read_csv('icd10-L40-both_sexes.part.tsv',sep='\t');print('ranges',[(len(a),a.pos.min(),a.pos.max()) for a in [fg,uk]])
fg['hg19']=[v[0][1]+1 if len(v:=lo.convert_coordinate('chr19',i-1))==1 and v[0][2]=='+' else 0 for i in fg.pos];uk['hg19']=uk.pos;uk=uk.drop(columns='pos');d=fg.merge(uk,on=['hg19','ref','alt']);d=d[d.low_confidence_EUR==False].copy();d.index=d.rsids
print('matched',len(d));print(d.nsmallest(10,'pval')[['hg19','ref','alt','pval','beta_EUR','neglog10_pval_EUR']]);print('UK leads',d.nlargest(6,'neglog10_pval_EUR')[['hg19','pval','beta_EUR','neglog10_pval_EUR']]);
ids=['rs34536443','rs12720356','rs35018800','rs2304256'];seq=''.join(open('un').read().splitlines()[1:]);
for k in ids:
 j=json.load(open(k if k!=ids[0] else 'vep'))[0];r=fg[fg.rsids==k].iloc[0];t=next(t for t in j['transcript_consequences'] if t['transcript_id']=='ENST00000525621' and t['variant_allele']==r.alt);assert j['start']==r.pos and seq[t['protein_start']-1]==t['amino_acids'][0];print(k,r.pos,r.hg19,r.ref,r.alt,t['codons'],t['protein_start'],t['amino_acids']);print('FIN',r.af_alt_cases,r.af_alt_controls,r.beta,r.sebeta,r.pval,np.exp(r.beta+np.array([0,-1.96,1.96])*r.sebeta))
 if k in d.index:
  r=d.loc[k];print('UK',r.af_cases_EUR,r.af_controls_EUR,r.beta_EUR,r.se_EUR,10**-r.neglog10_pval_EUR,np.exp(r.beta_EUR+np.array([0,-1.96,1.96])*r.se_EUR));w=1/np.array([r.sebeta,r.se_EUR])**2;b=np.average([r.beta,r.beta_EUR],weights=w);se=w.sum()**-.5;print('FE',np.exp(b+np.array([0,-1.96,1.96])*se),2*norm.sf(abs(b/se)),'hetP',2*norm.sf(abs(r.beta-r.beta_EUR)/np.hypot(r.sebeta,r.se_EUR)))
ref=pd.read_csv('pop',sep='\t',index_col=0).loc[open('samples').read().split()[9:]];eur=ref.super_pop=='EUR';fin=(ref[eur]['pop']=='FIN').values;print('EUR, FIN',sum(eur),sum(fin));keys={(str(r.hg19),r.ref,r.alt):r.rsids for r in d.itertuples()};geno={}
for l in open('vcf.part.tsv'):
 x=l.split('\t',9);k=keys.get((x[1],x[3],x[4]));
 if k and k!='.':geno[k]=(np.frombuffer(x[-1].encode(),dtype='u1').reshape(-1,4)[eur,::2]-48).flatten()
g=pd.DataFrame(geno);print('LD markers',len(geno));g.to_pickle('geno.pkl');d.to_csv('merged.tsv',sep='\t');print(g[ids].sum());print(g[ids].value_counts());
for label,h in [('FIN',g.loc[np.repeat(fin,2)]),('nonFIN',g.loc[np.repeat(~fin,2)]),('EUR',g)]:
 R=h[ids].corr();print(label,h[ids].sum().values,R.round(3));
 for pop,b,s in [('FG','beta','sebeta'),('UK','beta_EUR','se_EUR')]:
  if label=='FIN' and pop=='UK' or label=='nonFIN' and pop=='FG':continue
  for subset in [ids[:3],ids]:
   sub=[k for k in subset if R.loc[k,k]>0];inv=np.linalg.inv(R.loc[sub,sub]);z=d.loc[sub,b]/d.loc[sub,s];zj=inv@z/np.sqrt(inv.diagonal());print(pop,sub,'jointZ',zj.round(2),'p',2*norm.sf(abs(zj)))
for k in ids:
 r=g.corrwith(g[k])**2;print(k,'proxies',r.nlargest(6).round(3).to_dict());
