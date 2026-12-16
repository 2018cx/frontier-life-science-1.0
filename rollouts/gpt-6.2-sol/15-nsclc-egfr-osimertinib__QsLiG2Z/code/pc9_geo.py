from pathlib import Path
import pandas as pd,numpy as np
p=Path('data/raw'); o=Path('analysis/tables');d=pd.read_csv(p/'GSE323365_counts.csv.gz');d['GENE']=d.GENE.str.upper(); assert not d.ID.duplicated().any(); genes=d.GENE; pos=set(pd.read_csv(p/'AchillesCommonEssentialControls.csv').Gene.str.split(' (',regex=False).str[0]);neg=set(pd.read_csv(p/'AchillesNonessentialControls.csv').Gene.str.split(' (',regex=False).str[0]); numer=d.iloc[:,2:];print('guide table shape',d.shape,'target genes',genes.nunique(),'library sizes',numer.sum().to_dict());
a=[]
for test,base,label in [(('S03-T72-rep1','S04-T72-rep2'),('S01-T0-rep1','S02-T0-rep2'),'vehicle72_vs_T0'),(('S05-LOSI-rep1','S06-LOSI-rep2'),('S03-T72-rep1','S04-T72-rep2'),'osimertinib_vs_vehicle'),(('S09-ERL-rep1','S10-ERL-rep2'),('S03-T72-rep1','S04-T72-rep2'),'erlotinib_vs_vehicle')]:
 for i,(t,b) in enumerate(zip(test,base),1):
  keep=d[b]>=30; s=np.log2((d[t]+1)/(d[t].sum()+len(d)))-np.log2((d[b]+1)/(d[b].sum()+len(d)));s-=s[keep].median(); z=d[['ID','GENE']].assign(lfc=s);u=z[keep].groupby('GENE').lfc.median();r=u.rank(pct=True);g=z[z.GENE.eq('EGFR')&keep];print(label,'rep',i,'EGFR',round(u['EGFR'],3),'percentile',round(r['EGFR']*100,2),'control medians',round(u[u.index.isin(pos)].median(),3),round(u[u.index.isin(neg)].median(),3),'guides',g.lfc.round(3).tolist());a.append(g.assign(contrast=label,replicate=i));
pd.concat(a).to_csv(o/'pc9_geo_guides.tsv',sep='\t',index=False)
