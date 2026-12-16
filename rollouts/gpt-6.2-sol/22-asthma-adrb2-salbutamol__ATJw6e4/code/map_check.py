from pathlib import Path
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.ndimage import map_coordinates
from scipy.spatial.distance import cdist
import gzip,struct,numpy as np
p=Path('data/raw'); raw=gzip.decompress((p/'emd_map_ww').read_bytes()); h=raw[:1024]
nx,ny,nz,mode,sx,sy,sz,mx,my,mz=struct.unpack_from('<10i',h); cx,cy,cz,alpha,beta,gamma=struct.unpack_from('<6f',h,40);order=struct.unpack_from('<3i',h,64); extra=struct.unpack_from('<i',h,92)[0];origin=np.array(struct.unpack_from('<3f',h,196));assert mode==2 and order==(1,2,3) and (alpha,beta,gamma)==(90,90,90);vox=np.array([cx/mx,cy/my,cz/mz]); origin+=vox*np.array([sx,sy,sz]); g=np.frombuffer(raw,dtype='<f4',offset=1024+extra).reshape((nz,ny,nx)); print('grid xyz',nx,ny,nz,'voxel A',vox,'origin',origin,'global map rms',float(g.std()))
d=MMCIF2Dict(str(p/'7DHI.cif')); k=['label_comp_id','label_atom_id','type_symbol','Cartn_x','Cartn_y','Cartn_z']; a=[r for r in zip(*(d['_atom_site.'+q] for q in k)) if r[2] not in ['H','D']]; lig=[r for r in a if r[0]=='68H']; prot=np.array([r[3:] for r in a if r[0]!='68H'],float); coords=np.array([r[3:] for r in lig],float)
def sample(points): return map_coordinates(g,((points-origin)/vox).T[::-1],order=1,mode='constant',cval=np.nan)
s=sample(coords); print('ligand densities:',[(r[1],round(float(v),4)) for r,v in zip(lig,s)]); print('at 0.024 contour',sum(s>=.024),'/',len(s),'median',np.median(s),'mean',s.mean()); print('all non-ligand modeled heavy-atom points median',np.median(sample(prot))); 
# Shift the whole ligand by the same random 5-A vector at each trial, then
# separate translations that avoid modeled protein atoms from ones that overlap.
rng=np.random.default_rng(722); directions=rng.normal(size=(1000,3)); directions*=5/np.linalg.norm(directions,axis=1,keepdims=True); local=prot[np.linalg.norm(prot-coords.mean(axis=0),axis=1)<15]; shifted=coords[None,:,:]+directions[:,None,:]; nodip=cdist(shifted.reshape(-1,3),local).min(axis=1).reshape(len(directions),len(lig)); keep=(nodip>2).all(axis=1); scores=sample(shifted.reshape(-1,3)).reshape(len(directions),len(lig)).mean(axis=1); print('local translated-ligand control >2 A from nonligand atoms',sum(keep),'/',len(keep),'mean-density range',scores[keep].min(),scores[keep].max(),'count >= original',sum(scores[keep]>=s.mean())); print('no exclusion all shifts median and max',np.median(scores),scores.max())
