import pandas as pd,numpy as np,re
from itertools import combinations,product
from scipy.stats import rankdata,spearmanr
f='analysis/raw/GSE321679.xlsx.ncbi'; tabs=pd.read_excel(f,sheet_name=None,engine='openpyxl')
for i,s in enumerate(list(tabs)[:2]):
 d=tabs[s].set_index('GeneID'); d.columns=d.columns.str.strip(); t=d.loc[d.index[0]]; nt=[c for c in d if 'NT' in c]; tg=[c for c in d if c not in nt]; print(s,d.index[0],'T minus NT',t[tg].mean()-t[nt].mean(),'T',t[tg].tolist(),'NT',t[nt].tolist());
D={}; ids=None
for s in list(tabs)[2:]:
 d=tabs[s].set_index('ENSEMBL'); print(s,'shape',d.shape,'other non-ensembl labels',[k for k in d.index if not str(k).startswith('ENSG')][:20]); cols=d.columns.str.strip(); d.columns=cols; nt=[c for c in d if re.search(r'-(?:NT|DMSO)-',c)]; tg=[c for c in d if re.search(r'-(?:T|imatinib)-',c)]; d=d[sorted(nt,key=lambda c:c[-1])+sorted(tg,key=lambda c:c[-1])]; assert len(tg)==len(nt)==3 and d.index.is_unique; ids=set(d.index) if ids is None else ids&set(d.index); D[s]=d
ids=sorted(ids); print('fixed intersection',len(ids)); signs=np.array(list(product([1,-1],repeat=3))); labs=np.hstack([-signs,signs])/3; ix=0
F={}; R={};
for s,d in D.items():
 e=labs@d.loc[ids].to_numpy().T; assert np.isfinite(e).all(); F[s]=e; a=rankdata(e,axis=1);a-=a.mean(1,keepdims=True); R[s]=a/np.linalg.norm(a,axis=1,keepdims=True); print(s,'RMS response',np.sqrt(np.mean(e[ix]**2)),'ABL1 and BCR gene-level differences',[(j,float(labs[ix]@d.loc[j].to_numpy())) for j in ['ENSG00000097007.13','ENSG00000186716.15']]);
gm,gw,dw,dm=list(F); labeled=[]
for a,b in combinations(F,2):
 z=R[a]@R[b].T;r=z[ix,ix]; print('Spearman',a,'vs',b,round(r,4),'conditional exact positive p flipping within-batch labels in second contrast',np.mean(z[ix]>=r-1e-12)); labeled.append((a,b,r))
# Same score learned from genetic targeting (average effect across both lines; no imatinib data).
# Compute null for excess concordance in WT relative to mutant by independent treatment-label shuffles.
a=rankdata(F[gw][ix]+F[gm][ix]); a-=a.mean();a/=np.linalg.norm(a); w=R[dw]@a;m=R[dm]@a; obs=w[ix]-m[ix]; print('genetic consensus to WT,mutant and delta',w[ix],m[ix],obs,'exact nominal one-sided p',np.mean(w[:,None]-m[None,:]>=obs-1e-12));
pd.DataFrame({s:f[ix] for s,f in F.items()},index=ids).to_csv('analysis/tables/GSE321679_signatures.tsv',sep='\t',index_label='Ensembl');
