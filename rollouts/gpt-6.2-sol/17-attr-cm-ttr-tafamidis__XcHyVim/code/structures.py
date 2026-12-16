from pathlib import Path
from collections import defaultdict,Counter
import re,gzip,itertools,xml.etree.ElementTree as ET
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from rdkit import Chem
import gemmi
P=Path('/app/data/raw')
full=''.join((P/'uniprot').read_text().splitlines()[1:]); wt=full[20:]
def read(id,assembly=False):
 if assembly:
  with gzip.open(P/(id+'-assembly'),'rt') as f:return MMCIF2Dict(f)
 return MMCIF2Dict(str(P/(id+'.cif')))
cols='group_PDB type_symbol label_comp_id label_asym_id auth_asym_id auth_seq_id label_seq_id label_atom_id label_alt_id occupancy Cartn_x Cartn_y Cartn_z'.split()
def atoms(d):
 for gp,el,aa,asym,ch,r,ls,name,alt,occ,*xyz in zip(*(d['_atom_site.'+x] for x in cols)):
  if el.upper() not in ('H','D'):yield (gp,el,aa,asym,ch,int(r),ls,name,alt,float(occ),np.array(xyz,float))
def protein(rows):return [r for r in rows if r[6]!='.' and r[2]!='HOH']
def ranges(ks):return ','.join(f'{g[0]}–{g[-1]}' for _,v in itertools.groupby(enumerate(sorted(ks)),lambda z:z[1]-z[0]) if (g:=[x[1] for x in v]))
def rms(a,b):
 a=a-a.mean(0);b=b-b.mean(0);u,_,v=np.linalg.svd(a.T@b); D=np.diag([1,1,np.linalg.det(u@v)]);return np.sqrt(np.mean(np.sum((a@u@D@v-b)**2,axis=1)))
def byres(rows,ch,offset=0):return {r[5]-offset:(seq1(r[2]),r[-1]) for r in rows if r[4]==ch and r[7]=='CA' and r[8] in ('.','A')}
ccd=MMCIF2Dict(str(P/'ccd')); key=[d for t,d in zip(ccd['_pdbx_chem_comp_descriptor.type'],ccd['_pdbx_chem_comp_descriptor.descriptor']) if t=='InChIKey'][0]
mol=Chem.MolFromMolBlock((P/'taf_sdf').read_text().split('$$$$')[0]);print('Identity',ccd['_chem_comp.id'][0],key,Chem.MolToInchiKey(mol),ccd['_chem_comp.formula'][0]); assert key==Chem.MolToInchiKey(mol)
ref=byres(protein(list(atoms(read('1tta')))),'A');print('Reference length precursor, mature, apo CAs in chain A',len(full),len(wt),len(ref))
for id in '1ttb 1ttc 1ttr 4pwe 3tct 4his 6e6z 6e72 6fft 8ade 8e7d 8e7h 8e7i 8e7j 8pkg 9bdm 8tdn 8tdo'.split():
 d=read(id); p=protein(list(atoms(d))); chains=list(dict.fromkeys(r[4] for r in p)); em=d['_exptl.method']==['ELECTRON MICROSCOPY']; se=re.sub(r'\s','',d['_entity_poly.pdbx_seq_one_letter_code_can'][0]); offset=20 if se.startswith(full[:20]) and all(r[5]==int(r[6]) for r in p) else 0
 if id=='9bdm': offset=None # evaluate the deposited sequence by aligning across deletion
 m=byres(p,chains[len(chains)//2] if em else chains[0],offset or 0); common=sorted(ref.keys()&m.keys())
 diffs=[f'{wt[k-1]}{k}{v[0]}' for k,v in sorted(m.items()) if 0<k<=len(wt) and wt[k-1]!=v[0]] if offset is not None else ['deletion: inspected numbering separately']
 if id=='9bdm':print('9bdm coordinate tail',[(k,m[k][0]) for k in sorted(m) if k>116], 'reference',wt[116:])
 print('Fold',id,'EM' if em else 'crystal','resolution',(d.get('_em_3d_reconstruction.resolution') or d.get('_refine.ls_d_res_high'))[0],'author_offset',offset,'coords',ranges(m),'mismatches',','.join(diffs) or 'none','CAs_shared',len(common),'RMSD',f'{rms(np.array([m[k][1] for k in common]),np.array([ref[k][1] for k in common])):.2f}', 'rise',d.get('_em_helical_entity.axial_rise_per_subunit',['-'])[0]);
 if em:print(' EM chain allele check',[(c,[(k,byres(p,c,offset or 0).get(k,('- ',))[0]) for k in (24,84,122)]) for c in chains]);
for id in '1tta 1ttr 4pwe 3tct 4his 6e6z 6e72 6fft'.split():
 d=read(id,True); rows=list(atoms(d)); p=protein(rows); chains=sorted({r[4] for r in p});
 cr={c:[r for r in p if r[4]==c] for c in chains}
 pair={}
 for a,b in itertools.combinations(chains,2):
  x,y=cr[a],cr[b]; dm=cdist([q[-1] for q in x],[q[-1] for q in y]);i,j=np.where(dm<=4.5);pair[a,b]=len({(x[k][5],y[l][5]) for k,l in zip(i,j)})
 splits=[]
 for b in chains[1:]:
  dimer={chains[0],b};other=set(chains)-dimer;splits.append((sum(pair[tuple(sorted(pair_))] for pair_ in [dimer,other]),dimer,other))
 score,v,w=max(splits,key=lambda x:x[0]);print('Assembly',id,'chainpairs',pair,'dimers',sorted(v),sorted(w))
 lg=defaultdict(list); all_lig=[r for r in rows if r[2]=='3MI'];
 for r in all_lig:lg[r[3],r[8]].append(r)
 for k,l in sorted(lg.items()):
  dm=cdist([q[-1] for q in l],[q[-1] for q in p]); i,j=np.where(dm<=4);counts=Counter(p[z][4] for z in j); nearest={c:round(dm[:,[i for i,q in enumerate(p) if q[4]==c]].min(),2) for c in chains}; residues=sorted({(p[z][4],p[z][2],p[z][5]) for z in j});
  print(' Ligand',k,'nonH',len(l),'occ',sorted({r[9] for r in l}),'contact_pairs',dict(counts),'nearest',nearest,'bridges',bool(v&counts.keys() and w&counts.keys()),'residues',residues)
 if (P/(id+'-val')).exists():
  with gzip.open(P/(id+'-val'),'rt') as f: root=ET.parse(f).getroot()
  print(' Validation ligand chain, alt, RSCC, RSR, geometry flag',[(e.get('chain'),e.get('altcode'),e.get('rscc'),e.get('rsr'),e.get('ligand_geometry_outlier')) for e in root.findall('ModelledSubgroup') if e.get('resname')=='3MI'])
# Independently Fourier transform deposited map coefficients; these phases are model-informed.
r=gemmi.as_refln_blocks(gemmi.cif.read_file(str(P/'6e6z-sf')))[0]; grid=r.transform_f_phi_to_map('pdbx_FWT','pdbx_PHWT',sample_rate=3); vals=np.asarray(grid); s=gemmi.read_structure(str(P/'6e6z.cif'))
for ch in s[0]:
 for res in ch:
  if res.name!='3MI':continue
  pos=[a.pos for a in res if a.element.name not in ('H','D')]
  def z(ps):return np.array([(grid.interpolate_value(x)-vals.mean())/vals.std() for x in ps]);
  zs=z(pos); rng=np.random.default_rng(142); decoys=[]
  for t in rng.normal(size=(200,3)):
   t=2*t/np.linalg.norm(t);decoys.append(np.median(z([a+gemmi.Position(*t) for a in pos])))
  print('Model-phased map 6e6z',ch.name,'ligand atoms',len(pos),'median sigma',round(np.median(zs),2),'above 1 sigma',sum(zs>1),'of',len(zs),'shifted median [5,50,95] percentile',np.round(np.quantile(decoys,[.05,.5,.95]),2))
