import numpy as np
from Bio.PDB.MMCIFParser import MMCIFParser
from scipy.spatial import cKDTree
from scipy.ndimage import label
P=MMCIFParser(QUIET=True)
sets=[('8HEZ','LE6'),('7VSI','7R3'),('7WMV','1YI'),('7YNK',None),('7YNJ','GYP')]
for cutoff in [2.7,2.9,3.0,3.1,3.2]:
 print('\ncutoff',cutoff)
 for rid,ligcode in sets:
  m=P.get_structure(rid,f'/app/analysis/data/{rid}.cif')[0];ch=m['A'];cas={r.id[1]:np.array(r['CA'].coord,float) for r in ch if r.id[0]==' ' and 'CA' in r};ids=sorted(cas);ca=np.array([cas[i] for i in ids]);center=ca.mean(0);term=np.mean([cas[i] for i in ids[:10]+ids[-10:]]);inward=term-center;inward/=np.linalg.norm(inward);ext=-inward
  ref=np.array([1.,0,0]);
  if abs(inward@ref)>.8:ref=np.array([0,1.,0])
  u=np.cross(inward,ref);u/=np.linalg.norm(u);v=np.cross(inward,u);axes=np.array([u,v,ext])
  lr=[r for r in m.get_residues() if r.resname==ligcode];lig=lr[0] if lr else None;lcoords=np.array([np.array(a.coord,float) for a in lig]) if lig else center[None,:];lc=lcoords.mean(0)
  heavy=np.array([np.array(a.coord,float) for r in ch for a in r if r.id[0]==' ' and a.element!='H'])
  xs=np.arange(-16,16.1,1.);zs=np.arange(-32,32.1,1.);X,Y,Z=np.meshgrid(xs,xs,zs,indexing='ij');pts=np.stack([X.ravel(),Y.ravel(),Z.ravel()],1);cyl=np.sqrt(pts[:,0]**2+pts[:,1]**2)<=16
  world=lc+pts@axes;d,_=cKDTree(heavy).query(world);free1=(d>=cutoff)&cyl;free=free1.reshape(X.shape)
  lab,n=label(free,structure=np.ones((3,3,3)));freepts=pts[free1];labs=lab.ravel()[free1]
  # components having a free solvent voxel within 2.2 A of any atom of ligand/seed
  ligrel=(lcoords-lc)@axes.T;distlc=np.sqrt(((freepts[:,None,:]-ligrel[None,:,:])**2).sum(2)).min(1);near=np.unique(labs[distlc<=2.2]);near=near[near>0]
  render=[]
  for sid in near:
   comp=lab==sid;render.append((int(sid),bool(comp[:,:,-1].any()),bool(comp[:,:,0].any()),int(comp.sum())))
  print(rid,'contacting comps',render)
