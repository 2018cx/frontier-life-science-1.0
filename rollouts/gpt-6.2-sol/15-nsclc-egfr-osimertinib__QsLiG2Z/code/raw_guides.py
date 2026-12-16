from pathlib import Path
import numpy as np,pandas as pd
p=Path('data/raw/sanger_counts'); o=Path('analysis/tables'); i=pd.read_csv(p/'index.tsv',sep='\t'); m=pd.read_csv(o/'cohort_24q4.tsv',sep='\t').set_index('ModelID'); control_files=Path('data/raw'); pos=set(pd.read_csv(control_files/'AchillesCommonEssentialControls.csv').Gene.str.split(' (',regex=False).str[0]);neg=set(pd.read_csv(control_files/'AchillesNonessentialControls.csv').Gene.str.split(' (',regex=False).str[0]);
a=[];b=[];base=None
for _,q in i.iterrows():
 f=p/Path(q.file).name
 if not f.exists() or q.ModelID not in m.index: continue
 d=pd.read_csv(f,sep='\t'); sg=d.iloc[:,0]; x,y=d.iloc[:,2:].to_numpy().T; assert not sg.duplicated().any(); assert d.columns[-1]=='CRISPR_C6596666.sample'; s=pd.Series(y,index=sg).sort_index(); assert base is None or base.equals(s); base=s
 keep=y>=30; raw=np.log2((x+1)/(x.sum()+len(x)))-np.log2((y+1)/(y.sum()+len(y))); raw-=np.median(raw[keep]); d['lfc']=raw; d['screen']=f.name
 g=d[keep].groupby('gene').lfc.median(); a.append([q.ModelID,m.loc[q.ModelID,'CellLineName'],m.loc[q.ModelID,'group'],f.name,x.sum(),y.sum(),sum(keep),sum(d.gene.eq('EGFR')&keep),g['EGFR'],g.loc[g.index.isin(pos)].median(),g.loc[g.index.isin(neg)].median()]);b.append(d.loc[d.gene.eq('EGFR')&keep]);
u=pd.DataFrame(a,columns=['ModelID','line','group','screen','reads','reference_reads','guides_pass','EGFR_guides','EGFR_log2fc','essential_median','nonessential_median']); vs=pd.concat(b); print(u.round(3).to_string(index=False));print('Model replicate medians');print(u.groupby(['line','group'])[['EGFR_log2fc','essential_median','nonessential_median']].median().round(3).to_string());print(vs.pivot(index='sgRNA',columns='screen',values='lfc').round(2).to_string());u.to_csv(o/'sanger_raw_screens.tsv',sep='\t',index=False);vs.to_csv(o/'sanger_raw_egfr_guides.tsv',sep='\t',index=False)
