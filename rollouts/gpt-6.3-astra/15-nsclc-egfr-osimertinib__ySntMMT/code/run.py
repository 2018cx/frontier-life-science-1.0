import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu
p='/app/analysis/'
e=pd.read_csv(p+'CRISPRGeneEffect.csv',index_col=0);m=pd.read_csv(p+'Model.csv').set_index('ModelID'); col='EGFR (1956)'
# Model IDs are index
x=e[col].rename('effect').to_frame().join(m[['DepmapModelType','OncotreePrimaryDisease','CellLineName']])
print('rows',len(x),'lung',sum(x.DepmapModelType=='LUAD'))
print(x[x.DepmapModelType=='LUAD'].effect.describe().to_string())
# structural ligand residues and chain context from PDB
from Bio.PDB import PDBParser
s=PDBParser(QUIET=True).get_structure('x',p+'4ZAU.pdb')
for c in s[0]:
 print(c.id,len(list(c.get_residues())),[(r.resname,r.id[1]) for r in c if r.resname not in ['HOH']][:5])
h=pd.read_csv(p+'Hotspot.csv',index_col=0)
print('hotspot shape',h.shape,'EGFR?', [z for z in h if z.startswith('EGFR')])
if 'EGFR (1956)' in h:
 y=x.join(h['EGFR (1956)'].rename('hotspot')); print(y[y.DepmapModelType=='LUAD'].groupby('hotspot').effect.agg(['count','mean','median','std']))
 a=y[(y.DepmapModelType=='LUAD')&(y.hotspot==1)].effect.dropna();b=y[(y.DepmapModelType=='LUAD')&(y.hotspot!=1)].effect.dropna();print('MW',mannwhitneyu(a,b,alternative='less'))
