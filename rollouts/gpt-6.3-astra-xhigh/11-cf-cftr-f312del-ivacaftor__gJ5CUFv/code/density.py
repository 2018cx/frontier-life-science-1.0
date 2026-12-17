"""Check local experimental density at a common VX7 pose in sequence-matched wwPDB maps.
Rigid superposition uses protein positions alone. No ligand is fitted into the control maps.
"""
from structures import read,coords,protein,xyz,drug,out,src,base
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates
from scipy.spatial.distance import cdist
import gzip,struct

manifest=pd.read_csv(base/'maps.tsv',sep='\t').set_index('pdb')

def rmsd(x,y):return np.sqrt(np.mean(np.sum((x-y)**2,axis=1)))

def readmap(pdb):
    with gzip.open(src/manifest.loc[pdb,'file'],'rb') as f:
        header=f.read(1024)
        nx,ny,nz,mode,sx,sy,sz,mx,my,mz,a,b,c,al,be,ga,i,j,k=struct.unpack_from('<10i6f3i',header)
        nsymbt=struct.unpack_from('<i',header,92)[0]
        orig=struct.unpack_from('<3f',header,196)
        assert header[208:212]==b'MAP ' and mode==2 and (sx,sy,sz)==(0,0,0) and orig==(0,0,0)
        assert (al,be,ga)==(90,90,90) and (i,j,k)==(1,2,3) and mx==nx and my==ny and mz==nz
        f.read(nsymbt)
        vol=np.frombuffer(f.read(),dtype='<f4').reshape((nz,ny,nx))
        pitch=np.array([a/mx,b/my,c/mz])
        assert np.allclose(pitch,pitch[0])
    return vol,pitch

def sample(m,x):
    vol,pitch=m
    ijk=(x/pitch)[:,::-1]
    assert np.all(ijk>1) and np.all(ijk<np.array(vol.shape)-2)
    return map_coordinates(vol,ijk.T,order=1).astype(float)

def ca(d):
    pr=protein(d)
    return pr[pr.label_atom_id=='CA'].set_index('resid').sort_index()

def align(ref,target,q,rad):
    # Map reference frame to target frame using pocket CA atoms within rad A of ref ligand.
    a,b=ca(ref),ca(target)
    ids=a.index[cdist(xyz(a),q).min(1)<=rad].intersection(b.index)
    x,y=xyz(a.loc[ids]),xyz(b.loc[ids]);x0,y0=x.mean(0),y.mean(0)
    u,s,vh=np.linalg.svd((x-x0).T@(y-y0))
    rot=u@np.diag([1,1,np.sign(np.linalg.det(u@vh))])@vh
    move=lambda coords:(coords-x0)@rot+y0
    back=lambda coords:(coords-y0)@rot.T+x0
    return move,back,ids,rmsd(move(x),y)

records={pdb:coords(read(pdb)) for pdb in manifest.index}
ref,target=records['6O2P'],records['8EIQ']
q=xyz(drug(ref))
for r in [8,10,12]:
    move,_,ids,e=align(ref,target,q,r)
    print('Cross-holo fit',r,'A',len(ids), 'CAs rmsd',e,'same-named ligand atom rmsd',rmsd(move(q),xyz(drug(target))))

def context(d):return xyz(d[d.label_comp_id!='VX7'])

def compare(holo,control,radius,maps,pose_source=None):
    h,t=records[holo],records[control]
    if pose_source is None:pose_source=holo
    q=xyz(drug(records[pose_source]))
    if pose_source!=holo:
        transfer,_,_,_=align(records[pose_source],h,q,radius)
        q=transfer(q)
    move,back,ids,err=align(h,t,q,radius)
    # Shared grid in the frame of the VX7-bound model.
    axes=[np.arange(lo-6,hi+6,.5) for lo,hi in zip(q.min(0),q.max(0))]
    grid=np.array(np.meshgrid(*axes,indexing='ij')).reshape(3,-1).T
    ligand_dist=cKDTree(q).query(grid)[0]
    common=cKDTree(np.concatenate([context(h),back(context(t))]))
    other_dist=common.query(grid)[0]
    core=(ligand_dist<=1)&(other_dist>3)
    bg=(ligand_dist>=4)&(ligand_dist<=6)&(other_dist>4)
    assert core.sum()>200 and bg.sum()>200
    results=[]
    for pdb,xf in [(holo,lambda z:z),(control,move)]:
        d=records[pdb]
        m=maps[pdb]
        v=sample(m,xf(grid))
        probe=sample(m,xf(q))
        near_CA=sample(m,xyz(ca(d).loc[ids]))
        bg_avg=v[bg].mean()
        den=near_CA.mean()-bg_avg
        norm=lambda a:(np.mean(a)-bg_avg)/den
        assert den>0
        rows=dict(pose_source=pose_source,reference=holo,pdb=pdb,map=manifest.loc[pdb,'map'],fit_radius=radius,n_CA=len(ids),fit_rmsd=err if pdb!=holo else 0,
                  voxel_A=m[1][0],core_n=core.sum(),bg_n=bg.sum(),raw_core=v[core].mean(),raw_probe=probe.mean(),raw_CA=near_CA.mean(),raw_bg=bg_avg,
                  core_scaled=norm(v[core]),atom_scaled=norm(probe),dist_nearest_other=cdist(xf(q),context(d)).min(),
                  tight_scaled=norm(v[(ligand_dist<=.75)&(other_dist>3.5)]),wide_scaled=norm(v[(ligand_dist<=1.5)&(other_dist>3)]))
        results.append(rows)
        if radius==10 and pose_source==holo:
            np.savez_compressed(out/(pdb+'_map.npz'),ligand=xf(q),x=grid,dlig=ligand_dist,dother=other_dist,z=(v-bg_avg)/den,
                probe=(probe-bg_avg)/den,ref=near_CA,bg=bg_avg,ids=ids.to_numpy())
    return results

rows=[]
cross=[]
for holo,control in [('6O2P','6MSM'),('8EIQ','8EIO')]:
    maps={pdb:readmap(pdb) for pdb in [holo,control]}
    for rad in (8,10,12):rows.extend(compare(holo,control,rad,maps))
    cross.extend(compare(holo,control,10,maps,pose_source="8EIQ" if holo=="6O2P" else "6O2P"))
    del maps
frame=pd.DataFrame(rows)
print(frame.to_string(index=False));frame.to_csv(out/'map_comparison.csv',index=False)

df_cross=pd.DataFrame(cross)
print(df_cross.to_string(index=False));df_cross.to_csv(out/"map_transfer.csv",index=False)
