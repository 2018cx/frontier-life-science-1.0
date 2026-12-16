import pandas as pd,numpy as np
from scipy import stats
cells=['H2052','H2452','H28']
core_sac=['BUB1B','BUB3','MAD1L1','MAD2L1','MAD2L2','CDC20','TTK','KNTC1','NDC80','NUF2','ZWINT','SPC24','SPC25','CENPE','CENPF','SGO1','SGO2','PDS5A','PDS5B','ESPL1','PTTG1','AURKB','PLK1']
seg=['CENPA','CENPB','CENPC','CENPT','CENPU','CENPW','CENPX','CENPJ','KIF11','KIF23','NDC80','NUF2','SPC24','SPC25','ZWINT','KNTC1','TTK','BUB1B','BUB3','MAD1L1','MAD2L1','SGO1','SGO2','PDS5A','PDS5B','ESPL1','PTTG1','CDC20','AURKB','PLK1']
prolif=['MKI67','PCNA','CCNB1','CCNA2','CDK1','CDK2','AURKA','PLK1','CDC20']
key=['BUB1','BUB1B','BUB3','MAD1L1','MAD2L1','SGO1','SGO2','CDC20','CCNB1','CCNA2','CDKN1A','AURKA','AURKB','PLK1','CENPE','CENPF','NDC80','NUF2','SPC24','SPC25','ZWINT','KNTC1','TTK','PTTG1','ESPL1','PDS5A','PDS5B','MKI67','PCNA','CDK1','CDK2']
rows=[]; score_rows=[]
for cell in cells:
 d=pd.read_csv(f'/app/analysis/gse292620_{cell}_logcpm.csv',index_col=0)
 # columns are samples
 ko=d[['g5_1','g5_2']]; ct=d[['Ren_1','Ren_2']]
 lfc=ko.mean(axis=1)-ct.mean(axis=1)
 for g in key:
  if g in d.index:
   rows.append(dict(cell=cell,gene=g,KO_1=d.loc[g,'g5_1'],KO_2=d.loc[g,'g5_2'],control_1=d.loc[g,'Ren_1'],control_2=d.loc[g,'Ren_2'],log2FC=lfc[g]))
 # scores per sample; mean log2CPM across genes, exclude BUB1 from SAC/seg
 for name,genes in [('core_SAC_exBUB1',core_sac),('chromosome_segregation_exBUB1',seg),('proliferation',prolif)]:
  genes=[g for g in genes if g in d.index]
  s=d.loc[genes].mean(axis=0)
  score_rows.append(dict(cell=cell,set=name,n_genes=len(genes),KO_1=s['g5_1'],KO_2=s['g5_2'],control_1=s['Ren_1'],control_2=s['Ren_2'],log2FC=s[['g5_1','g5_2']].mean()-s[['Ren_1','Ren_2']].mean()))
r=pd.DataFrame(rows); r.to_csv('/app/analysis/gse292620_key_gene_effects.csv',index=False)
s=pd.DataFrame(score_rows); s.to_csv('/app/analysis/gse292620_set_scores.csv',index=False)
print('KEY GENE EFFECTS'); print(r.pivot(index='gene',columns='cell',values='log2FC').round(3).to_string())
print('\nSET SCORES'); print(s.to_string(index=False))
# per-cell sign consistency
for setname,sub in s.groupby('set'):
 print(setname,'all negative?',bool((sub.log2FC<0).all()),'mean',sub.log2FC.mean(),'values',sub.log2FC.round(3).tolist())
# paired across cell lines for key genes
p=r.pivot(index='gene',columns='cell',values='log2FC')
for g in ['BUB1','BUB1B','BUB3','MAD2L1','CDC20','CCNB1','CCNA2','CDKN1A','SGO1']:
 print(g,p.loc[g].round(3).to_dict(),'mean',p.loc[g].mean(),'sd',p.loc[g].std(ddof=1))
