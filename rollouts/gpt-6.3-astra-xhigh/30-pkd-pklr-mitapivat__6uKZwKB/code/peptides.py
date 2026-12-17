from fetch import *
import pandas as pd,numpy as np,json
from Bio import SeqIO
refs=[(r.id.split('|')[1],str(r.seq)) for f in ['pklr','pkm'] for r in SeqIO.parse(raw/(f+'.fa'),'fasta')]
R,L=[v for k,v in refs[:2]]
common=0
for a,b in zip(R[::-1],L[::-1]):
    if a!=b:break
    common+=1
print('lengths',[(k,len(v)) for k,v in refs], 'shared R/L suffix',common,'different starts',R[:-common],L[:-common])
d=pd.read_csv(raw/'peptides.txt.gz',sep='\t',low_memory=False)
print('input',len(d)); d=d[(d.Reverse!='+')&(d['Potential contaminant']!='+')&(d.PEP<=.01)&(d['MS/MS Count']>=1)].copy(); print('pass',len(d))
def norm(s):return s.replace('I','L')
def group(q):
    r,l,*m=[norm(q) in norm(s) for _,s in refs]
    if any(m):return 'shared_M' if r or l else 'M_only'
    if r and l:return 'RL'
    if r:return 'R_only'
    if l:return 'L_only'
    return '-'
d['type']=d.Sequence.map(group);p=d[d.type!='-'].copy()
print('matches:',p.type.value_counts().to_dict());p['startR']=p.Sequence.apply(lambda q:norm(R).find(norm(q))+1)
ss=[i[10:] for i in d if i.startswith('Intensity ')]
rows=[]
for s in ss:
    ok=p['Identification type '+s].eq('By MS/MS'); sub=p[ok]
    rows.append(dict(sample=s,**{k:(sub.type==k).sum() for k in ['R_only','RL','L_only','M_only','shared_M']},**{t.Sequence:t['Intensity '+s] if ok.loc[i] else '-' for i,t in p[p.type=='R_only'].iterrows()}))
print(p[p.type=='R_only'][['Sequence','PEP','Proteins','MS/MS Count','startR']].to_string(index=False))
z=pd.DataFrame(rows);print(z.to_string(index=False)); print(z.groupby(z['sample'].str.split('_').str[0]).agg({'R_only':['size','sum',lambda x:(x>0).sum(),lambda x:(x==2).sum()],'RL':['min','max'],'M_only':['min','max']}))
z.to_csv(tab/'peptide_counts.tsv',sep='\t',index=False);p[['type','Sequence','startR','PEP','Proteins','MS/MS Count']+['Identification type '+s for s in ss]+['Intensity '+s for s in ss]].to_csv(tab/'pk_peptides.tsv',sep='\t',index=False)
print('GTEx v8 TPM',pd.DataFrame(json.load(open(raw/'gtex.json'))['data']).pivot(index='tissueSiteDetailId',columns='transcriptId',values='median').loc[['Liver','Whole_Blood']].to_string())
