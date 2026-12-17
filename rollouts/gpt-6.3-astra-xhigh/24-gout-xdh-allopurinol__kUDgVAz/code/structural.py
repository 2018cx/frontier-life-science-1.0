from pathlib import Path
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial.distance import cdist
import numpy as np,gzip,re
raw=Path('raw');
for p in ['3BDJ','8J79','7D6O','3EUB','3NRZ','3AMZ','1N5X']:
 d=MMCIF2Dict(str(raw/(p+'.cif'))); group=d['_atom_site.group_PDB'];comp=d['_atom_site.label_comp_id'];ch=d['_atom_site.auth_asym_id']; idx=[i for i,(g,c) in enumerate(zip(group,comp)) if g=='HETATM' and c in ['141','XAN','HPA','URC','TEI']];print('\n',p,'resolution',d['_refine.ls_d_res_high'][0])
 for residue in sorted(set((comp[i],ch[i],d['_atom_site.auth_seq_id'][i]) for i in idx)):
  ix=[i for i in idx if (comp[i],ch[i],d['_atom_site.auth_seq_id'][i])==residue];xyz=np.array([[float(d['_atom_site.Cartn_'+k][i]) for k in 'xyz'] for i in ix]);names=[d['_atom_site.auth_atom_id'][i] for i in ix];pi=[i for i,(g,c) in enumerate(zip(group,ch)) if g=='ATOM' and c==residue[1] and d['_atom_site.type_symbol'][i] not in ['H','D']];px=np.array([[float(d['_atom_site.Cartn_'+k][i]) for k in 'xyz'] for i in pi]);dst=cdist(xyz,px);dmin=dst.min(1);closest=dst.argmin(1);rn=[d['_atom_site.auth_comp_id'][pi[i]]+d['_atom_site.auth_seq_id'][pi[i]]+':'+d['_atom_site.auth_atom_id'][pi[i]] for i in closest];print('residue',residue,'atoms',len(ix),'min',round(dst.min(),2),'contacts<=4',int((dst<4).sum()),'nearest',[(names[i],rn[i],round(dmin[i],2)) for i in np.argsort(dmin)[:6]])
 if p in ['3BDJ','8J79']:
  t=gzip.open(raw/(p.lower()+'.xml.gz'),'rt').read();print('validation',[x for x in re.findall(r'<ModelledSubgroup[^>]*resname="141"[^>]*>',t)][:4])
