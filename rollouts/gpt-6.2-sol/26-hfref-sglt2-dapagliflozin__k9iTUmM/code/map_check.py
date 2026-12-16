from pathlib import Path
import numpy as np,gzip,struct,json,xml.etree.ElementTree as ET
from scipy.ndimage import map_coordinates
from scipy.spatial.transform import Rotation
from scipy.spatial.distance import cdist
from Bio.PDB import MMCIFParser
p=Path('/app/data/raw')
with gzip.open(p/'map_wwpdb','rb') as g:
 h=g.read(1024);nx,ny,nz,mode,sx,sy,sz,mx,my,mz=struct.unpack_from('<10i',h); assert (mode,sx,sy,sz)==(2,0,0,0) and struct.unpack_from('<3i',h,64)==(1,2,3)
 steps=np.array(struct.unpack_from('<3f',h,40))/[mx,my,mz]; origin=np.array(struct.unpack_from('<3f',h,196)); g.read(struct.unpack_from('<i',h,92)[0]); grid=np.frombuffer(g.read(),'<f4').reshape(nz,ny,nx)
meta=(p/'EMD-34705.json').read_bytes(); meta=json.loads(gzip.decompress(meta) if meta[:2]==b'\x1f\x8b' else meta);cut=next(x['level'] for x in meta['map']['contour_list']['contour'] if x['primary'])
model=MMCIFParser(QUIET=True).get_structure('8HEZ',p/'8HEZ.cif')[0]; lig=next(r for r in model['A'] if r.resname=='LE6'); L=np.array([a.coord for a in lig]); N=[a.name for a in lig]; P=np.array([a.coord for a in model.get_atoms() if a.get_parent().id[0]==' ']);
def values(x):return map_coordinates(grid,((x-origin)/steps).T[::-1],order=1,mode='constant',cval=np.nan)
print('map geometry',grid.shape,steps,origin,'contour',cut,'map sigma',grid.std()); v=values(L)
print('ligand density median and fraction above contour',np.median(v),int(sum(v>=cut)),len(v)); print('ligand positions and interpolated signal',[(n,round(float(x),4)) for n,x in zip(N,v)])
near=P[cdist(P,L).min(1)<4]; k=values(near); print('protein neighbor atom density median and above contour',np.median(k),int(sum(k>=cut)),len(k))
rng=np.random.default_rng(529); c=L.mean(0); rotations=Rotation.random(10000,random_state=rng).as_matrix(); transforms=(L-c)@rotations+c
scores=np.array([np.mean(values(z)) for z in transforms]); clash=np.array([cdist(z,near).min()<2.0 for z in transforms]); print('rigid rotations about center: native mean',v.mean(),'random mean quantiles',np.quantile(scores,[.5,.95,.99,1]),'random >= native',sum(scores>=v.mean()),'no local-protein clash',sum(~clash),'of these >= native',sum((~clash)&(scores>=v.mean())))
# Deposited validation for a separate geometry/fit cross-check.
with gzip.open(p/'validation.xml.gz') as f:
 el=ET.parse(f).getroot()
for r in el.iter('ModelledSubgroup'):
 if r.get('chain')=='A' and r.get('resname') in ('LE6','NA','NAG'):
  print('wwPDB component',r.get('resname'),{k:r.get(k) for k in ['residue_inclusion','Q_score','mogul_angles_rmsz','mogul_bonds_rmsz']})
# Two reconstructions from separately split particles. Compare equivalent positions;
# coordinate refinement used the combined map, so this is a reproducibility check.
halves=[]
for fn in ('emd_34705_half_map_1.map.gz','emd_34705_half_map_2.map.gz'):
 with gzip.open(p/fn) as f:
  hh=f.read(1024); assert hh[:76]==h[:76] and hh[196:208]==h[196:208]; f.read(struct.unpack_from('<i',hh,92)[0]);grid=np.frombuffer(f.read(),'<f4').reshape(nz,ny,nx)
 vals=values(L); halves.append(vals); scored=np.array([np.mean(values(z)) for z in transforms]);print('half map',fn,'ligand native mean',vals.mean(),'random median',np.median(scored),'random max',scored.max(),'rank exceedances',sum(scored>=vals.mean()))
print('paired ligand atom density correlation r',np.corrcoef(halves)[0,1]);print('gate/sugar Cl density both halves',[(n,round(float(a),4),round(float(b),4)) for n,a,b in zip(N,*halves) if n in ('CL1','O3','O4','O5','O6')])
