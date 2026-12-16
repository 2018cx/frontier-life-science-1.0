from pathlib import Path
import json, re
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import pandas as pd
import numpy as np
from scipy.stats import spearmanr
p=Path(__file__).parent; raw=p/'raw'
doses=[0,3,10,30,100,300,1000,3000,30000]
conds=['DMSO']+[f'{x}nM' for x in doses[1:]]
pg=pd.read_csv(raw/'Baricitinib_proteinGroups.txt',sep='\t',low_memory=False)
pep=pd.read_csv(raw/'Baricitinib_peptides.txt',sep='\t',low_memory=False)
t=pep.loc[pep.Proteins.eq('Q2M2I8') & pep['Reverse'].isna() & pep['Potential contaminant'].isna()].copy()
assert len(t)==t.Sequence.nunique()
for g in ['AAK1','BMP2K','CDK2','MAPK1','JAK1','TYK2']:
    a=pg.loc[pg['Gene names'].eq(g)].iloc[0]; y=a[['LFQ intensity '+x for x in conds]].to_numpy(float); print(g,a[['Protein IDs','Unique peptides','Q-value','Unique sequence coverage [%]','Reverse','Potential contaminant']].to_dict()); print('LFQ scaled to DMSO:',np.round(y/y[0],6)); print('MS/MS counts:',a[['MS/MS Count '+x for x in conds]].to_list())
    if g=='AAK1':
        rel=pd.read_csv(raw/'Baricitinib_supplement_final.csv',usecols=lambda c:c=='Gene Name' or c.startswith('Relative Intensity')); ref=rel.loc[rel['Gene Name'].eq(g)].iloc[0,1:].to_numpy(float); print('MaxQuant LFQ reproduces relative-intensity column (max abs diff)',np.max(np.abs(y/y[0]-ref)))
intcols=['Intensity '+x for x in conds]; v=t[intcols]; k=v.iloc[:,0]>0; complete=(v>0).all(axis=1); print('AAK1 unique peptide rows',len(t),'nonzero vehicle',k.sum(),'all doses quantified',complete.sum()); print('nonzero peptide counts across dose',v.gt(0).sum().to_dict())
rel=v.loc[complete].div(v.loc[complete].iloc[:,0],axis=0); print('complete peptide median relative (selection favors detection at high dose):',rel.median().round(4).tolist()); print('complete peptide per-curve rho:',[round(spearmanr(doses,y).statistic,3) for y in rel.to_numpy()]);
t[['Sequence','Start position','End position','PEP',*intcols]].to_csv(p/'tables'/'aak1_unique_peptides.tsv',sep='\t',index=False)
pub=json.loads((raw/'baricitinib_identity.txt').read_text())['PropertyTable']['Properties'][0]; ccd=MMCIF2Dict(str(raw/'ccd.txt')); key=ccd['_pdbx_chem_comp_descriptor.descriptor'][ccd['_pdbx_chem_comp_descriptor.type'].index('InChIKey')]; assert key==pub['InChIKey']; print('identity',pub['CID'],key,ccd['_chem_comp.id'])
mapq=json.loads((raw/'aak1_structures.txt').read_text())['Q2M2I8']; domain={z['pdb_id'] for z in mapq if z['unp_end']-z['unp_start']>250}; drug={z['pdb_id'] for z in json.loads((raw/'pdbe_comp.txt').read_text())['3JW']}; print('PDBe AAK1 domain coverage entries',sorted(domain),'drug PDB IDs',sorted(drug),'intersection',sorted(domain&drug))
for i in sorted(domain|drug):
    c=MMCIF2Dict(str(raw/(i+'.cif'))); real=set(c['_atom_site.label_comp_id']); print(i,c['_struct_ref.pdbx_db_accession'],c['_refine.ls_d_res_high'],sorted(set(c['_pdbx_entity_nonpoly.comp_id'])&real))
