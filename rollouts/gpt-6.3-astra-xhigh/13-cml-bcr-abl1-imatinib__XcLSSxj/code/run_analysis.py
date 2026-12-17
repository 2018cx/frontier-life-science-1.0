import csv,pandas as pd,numpy as np,json, re
# DepMap CML dependency summary
m=pd.read_csv('data/Model.csv'); cml=m[m.DepmapModelType.eq('CMLBCRABL1')]; ids=set(cml.ModelID)
with open('data/CRISPRGeneEffect.csv',newline='') as f:
 r=csv.reader(f); h=next(r); i={x:j for j,x in enumerate(h)}; rows=[];allv=[];my=[]
 for row in r:
  if not row:continue
  try:v=float(row[i['ABL1 (25)']])
  except:continue
  allv.append(v)
  if row[0] in ids:rows.append((row[0],v))
print('CML ABL1 dependency rows',len(rows),'values',rows)
print('CML summary mean median range',np.mean([v for _,v in rows]),np.median([v for _,v in rows]),min(v for _,v in rows),max(v for _,v in rows))
print('all ABL1 n median quantiles',len(allv),np.median(allv),np.quantile(allv,[.1,.25,.5,.75,.9]))
# fusion support
f=pd.read_csv('data/OmicsFusionFiltered.csv'); fx=f[f.FusionName.eq('BCR--ABL1')]; print('fusion rows',len(fx),'unique models',fx.ModelID.nunique(),'CML models with call',fx[fx.ModelID.isin(ids)].ModelID.nunique(),'CML total',len(cml));print(fx[fx.ModelID.isin(ids)][['ModelID','JunctionReadCount','SpanningFragCount','FFPM']].to_string(index=False))
# kinase panel
k=pd.read_csv('data/aid493040_full.csv',skiprows=[1]); im=k[k.PUBCHEM_CID.eq(5291)]; print('kinome panel records',len(im),'active',sum(im['qualifier'].isna()),'ABL1',im[im['Panel Name'].eq('ABL1')][['qualifier','pKi','Panel Name']].to_dict('records'),'PDGFRA/B',im[im['Panel Name'].isin(['PDGFRA','PDGFRB'])][['qualifier','pKi','Panel Name']].to_dict('records'));print('panel max pKi',im.pKi.max(),'n with pKi',im.pKi.notna().sum(),'quant',im.pKi.describe().to_dict())
# LINCS imatinib TAS
D=pd.read_excel('data/Study20000_TargetAffinitySpectrum.xlsx',sheet_name='Data'); z=D[D.hmsid.eq(10023)]; print('LINCS imatinib hmsid rows',len(z),'class counts',z.classmin.value_counts().sort_index().to_dict()); print('LINCS selected',z[z.approvedSymbol.isin(['ABL1','ABL2','PDGFRA','PDGFRB','KIT','SRC','LYN','FYN','CSF1R','DDR1','DDR2','BCR','FGFR1','FGFR2','FGFR3','FGFR4','FLT3','KDR','NTRK1','NTRK2','NTRK3'])].to_string(index=False))
# DMS
s=pd.read_csv('data/BCR-ABL_DMS_Screen.csv');g=pd.read_csv('data/BCR-ABL_DMS_GrowthRates_Statistics.csv');print('DMS n',len(s),'replicate corr',s[['ct_screen1_after','ct_screen2_after']].corr().iloc[0,1],'growth n median range padj<.05',len(g),g.growth_rate.median(),g.growth_rate.min(),g.growth_rate.max(),sum(g.padj<.05));
for pos in [250,253,315,318,271]:
 q=g[g.mut.str.match(fr'^[A-Z]{pos}[A-Z]$')];print('DMS pos',pos,'n',len(q),'minmax',q.growth_rate.min(),q.growth_rate.max(),'best',q.sort_values('growth_rate').head(3).mut.tolist())
# patient annotation
cells=pd.read_csv('data/cells.gz',sep='\t'); print('single-cell status by stage',cells.groupby(['Stage_1','Stage_2']).BCR_ABL_status.agg(['size',lambda x:(x=='positive').sum()]).to_string())
