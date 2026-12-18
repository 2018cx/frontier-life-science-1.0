import re,shlex,numpy as np, pandas as pd
from pathlib import Path
from scipy.spatial.distance import cdist
from scipy import stats

def parse_atom_site(path):
 lines=Path(path).read_text(errors='ignore').splitlines(); i=0
 while i<len(lines):
  if lines[i].strip()=='loop_':
   i+=1; cols=[]
   while i<len(lines) and lines[i].startswith('_'):
    cols.append(lines[i].strip()); i+=1
   rows=[]
   while i<len(lines) and lines[i].strip() and not lines[i].startswith(('loop_','_','data_')):
    try: rows.append(shlex.split(lines[i]))
    except: pass
    i+=1
   if any(c.startswith('_atom_site.') for c in cols):
    idx={c:j for j,c in enumerate(cols)}; out=[]
    for r in rows:
     if len(r)<len(cols): continue
     if r[idx['_atom_site.group_PDB']] not in ('ATOM','HETATM'): continue
     alt=r[idx['_atom_site.label_alt_id']]
     if alt not in ('.','A'): continue
     out.append({'group':r[idx['_atom_site.group_PDB']], 'resname':r[idx['_atom_site.label_comp_id']],'chain':r[idx['_atom_site.auth_asym_id']],'resseq':r[idx['_atom_site.auth_seq_id']],'atom':r[idx['_atom_site.auth_atom_id']],'element':r[idx['_atom_site.type_symbol']],'x':float(r[idx['_atom_site.Cartn_x']]),'y':float(r[idx['_atom_site.Cartn_y']]),'z':float(r[idx['_atom_site.Cartn_z']])})
    return pd.DataFrame(out)
  else: i+=1
 raise Exception('no atom_site')

for pdb in ['1EQG','4PH9']:
 df=parse_atom_site(f'/app/analysis/pdb/{pdb}.cif')
 print('\n###',pdb,'atoms',len(df),'chains',df.chain.unique().tolist())
 # Print nonwater/non-sugar ligands
 bad={'HOH','NAG','BOG','EDO','FUC','BMA','MAN','NDG','FLC','HEM','AKR','IBP'}
 print('noncommon',df[~df.resname.isin(bad)].groupby(['resname','chain','resseq']).size())
 protein=df[df.groupby(['chain','resseq']).size().index.isin([])] if False else df[~df.resname.isin(bad)]
 # identify protein chain and IBP coords; nearest protein residues for each IBP atom
 for ligchain in df[df.resname=='IBP'].chain.unique():
  lig=df[(df.resname=='IBP')&(df.chain==ligchain)]
  for protchain in protein.chain.unique():
   prot=protein[protein.chain==protchain]
   if len(prot)<500: continue
   # restrict protein residues excluding glycan/hem
   if len(prot)<500: continue
   D=cdist(lig[['x','y','z']],prot[['x','y','z']])
   mind=D.min(axis=0)
   # contacts within 4.0A: unique residues and closest heavy atom per residue
   hit=prot.loc[mind<4.0,['resseq','resname','atom']].copy(); hit['distance']=mind[mind<4.0]
   print('IBP chain',ligchain,'protein chain',protchain,'residues',hit.resseq.nunique(),'contacts',len(hit),'closest',hit.sort_values('distance').head(12).to_dict('records'))
