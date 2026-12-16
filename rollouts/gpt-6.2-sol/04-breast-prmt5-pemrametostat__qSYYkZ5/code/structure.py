from pathlib import Path
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from rdkit import Chem
import numpy as np
import xml.etree.ElementTree as ET
import gzip, json, gemmi
from scipy.spatial.distance import cdist
D=Path('/app/data/raw'); O=Path('/app/analysis/tables'); O.mkdir(exist_ok=True)
def load(i): return MMCIFParser(QUIET=True).get_structure(i,str(D/f'{i}.cif'))[0]
a,b=load('9MGL'),load('4GQB')
cif=MMCIF2Dict(str(D/'9MGL.cif'))
lig=a['A'][('H_A1BLM',701,' ')]; mta=a['A'][('H_MTA',702,' ')]
ref=b['A'][('H_0XU',701,' ')]; pep=[r for r in b['C'] if r.id[0]==' ']
seq=''.join((D/'O14744.fasta').read_text().splitlines()[1:]); aa=[r for r in a['A'] if r.id[0]==' ']; at=[r for r in aa if 1<=r.id[1]<=len(seq)]
print('METHOD META',*[cif[k] for k in ['_exptl.method','_refine.ls_d_res_high','_refine.ls_R_factor_R_work','_refine.ls_R_factor_R_free']]); print('PRMT5 sequence',sum(seq1(r.resname)==seq[r.id[1]-1] for r in at),len(at),len(seq))
m=Chem.SDMolSupplier(str(D/'pemrametostat.sdf'))[0]; rc=Chem.MolFromSmiles(json.loads((D/'A1BLM.json').read_text())['rcsb_chem_comp_descriptor']['SMILES_stereo']); print('SDF / CCD',Chem.MolToInchiKey(m),Chem.MolToInchiKey(rc),Chem.RemoveHs(m).GetNumAtoms(),len([t for t in lig if t.element not in ('H','D')]))
def heavy(res): return [t for t in res.get_atoms() if t.element not in ('H','D')]
def xyz(at): return np.array([t.coord for t in at]);
def contacts(v,w):
 d=cdist(xyz(v),xyz(w)); i,j=np.unravel_index(np.argmin(d),d.shape); return d[i,j],v[i].name,w[j].name
l=heavy(lig)
for ch in a:
 rows=[]
 for r in [z for z in ch if z.id[0]==' ']:
  d,x,y=contacts(l,heavy(r));
  if d<=4: rows.append((r.resname,r.id[1],x,y,round(d,3)))
 print('contacts <=4A chain',ch.id,rows)
 print('closest protein distance',ch.id,contacts(l,[t for r in ch if r.id[0]==' ' for t in heavy(r)]))
print('MTA contact',contacts(l,heavy(mta))); print('ligand B & occupancy',float(np.mean([t.bfactor for t in l])),min(t.occupancy for t in l),max(t.occupancy for t in l))
for e in ET.parse(gzip.open(D/'9mgl_validation.xml.gz')).getroot():
 if e.get('resname') in ('A1BLM','MTA'): print('wwPDB density validation',e.attrib)
matched=[(r,b['A'][r.id]) for r in aa if r.id in b['A'] and 'CA' in r and 'CA' in b['A'][r.id] and r.resname==b['A'][r.id].resname]
# Align pocket-containing catalytic region at corresponding positions (both human PRMT5).
cat=[(r,s) for r,s in matched if 300<=r.id[1]<=630]; fit=Superimposer(); fit.set_atoms([r['CA'] for r,s in cat],[s['CA'] for r,s in cat]); fit.apply(list(b.get_atoms())); print('alignment CA count/RMSD',len(cat),fit.rms)
for r in pep:
 print('H4',r.resname,r.id[1],contacts(l,heavy(r)))
print('reference SAM analogue vs ligand / MTA',contacts(l,heavy(ref)),contacts(heavy(mta),heavy(ref)))
# Deposited model phased map coefficients; these are not an unbiased ligand omit map.
rb=gemmi.as_refln_blocks(gemmi.cif.read_file(str(D/'9MGL_sf.cif')))[0]
for f,p in [('pdbx_FWT','pdbx_PHWT'),('pdbx_DELFWT','pdbx_DELPHWT')]:
 grid=rb.transform_f_phi_to_map(f,p,sample_rate=4); grid.normalize(); z=[grid.interpolate_value(gemmi.Position(*map(float,t.coord))) for t in l]; print(f,'grid',grid.shape,'ligand heavy atom site Z mean/min/max',np.round([np.mean(z),min(z),max(z)],3),'fraction >1σ',sum(x>1 for x in z),len(z));
 (O/f'{f}_ligand_density.tsv').write_text('atom\tx\ty\tz\tmap_sigma\n'+'\n'.join(f'{t.name}\t'+ '\t'.join(f'{v:.3f}' for v in [*t.coord,s]) for t,s in zip(l,z))+'\n')
