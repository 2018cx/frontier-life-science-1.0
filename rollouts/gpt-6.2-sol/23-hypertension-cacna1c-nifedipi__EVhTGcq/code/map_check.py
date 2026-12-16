import mrcfile,numpy as np
from scipy.ndimage import map_coordinates
from scipy.spatial.distance import cdist
from structure import atoms,cif,xyz,chain
with mrcfile.open('data/raw/emd_9866_full.map.gz') as m:
 h=m.header;print('map',m.data.shape,m.voxel_size,h.origin,h.mapc,h.mapr,h.maps)
 assert (h.mapc,h.mapr,h.maps)==(1,2,3) and not any([h.nxstart,h.nystart,h.nzstart])
 voxel=np.array([m.voxel_size[x] for x in 'xyz']); origin=np.array([h.origin[x] for x in 'xyz']);
 def rho(x):return map_coordinates(m.data,((x-origin)/voxel).T[::-1],order=1)
 d=cif('6JP5');a=atoms(d);x=xyz(a[a.label_comp_id=='C5U']);p=xyz(a[a.label_comp_id!='C5U']);c=xyz(chain(d));
 near=c[cdist(c,x).min(1)<4]; print('C5U rho min median max',np.quantile(rho(x),[0,.5,1]),'contact protein',np.quantile(rho(near),[0,.5,1]));
 rng=np.random.default_rng(136); u=rng.normal(size=(20000,3));u*= (rng.uniform(4,9,len(u))/np.linalg.norm(u,axis=1))[:,None];p=p[cdist(p,x).min(1)<12]; dec=[]
 for vec in u:
  X=x+vec
  if cdist(X,p).min()>=2.0:dec.append(np.mean(rho(X)))
 print('ligand mean',rho(x).mean(),'decoy shifts',len(dec),'quantiles',np.quantile(dec,[0,.5,.95,.99,1]),'fraction >=',np.mean(np.asarray(dec)>=rho(x).mean()),'global RMS',h.rms)
