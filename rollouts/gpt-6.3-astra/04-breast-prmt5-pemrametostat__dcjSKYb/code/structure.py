import gemmi as g,numpy as np
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation
x=g.read_structure('9mgl.cif')[0];y=g.read_pdb('4GQB')[0];a=x['A'];b=y['A']
def atoms(chain,sel):return [(r.name+str(r.seqid.num),t.name,np.array(list(t.pos))) for r in chain if sel(r) for t in r if not t.element.is_hydrogen and t.altloc in ('\x00','A')]
def coords(l):return np.array([v[2] for v in l])
l=atoms(a,lambda r:r.name=='A1BLM');p=atoms(a,lambda r:r.het_flag=='A');d=coords(l);print(len(l));m=cdist(d,coords(p));print('contacts',sorted(set(v[0] for v,t in zip(p,m.min(0)) if t<4)))
for i,j in zip(*np.where(m<3.3)):
 if l[i][1][0] in 'NO' and p[j][1][0] in 'NO':print(l[i][1],p[j][:2],round(m[i,j],2))
print('MTA',cdist(d,coords(atoms(a,lambda r:r.name=='MTA'))).min())
def ca(c):return {r.seqid.num:np.array(list(r['CA'][0].pos)) for r in c if 'CA' in r}
u,v=ca(a),ca(b);h=atoms(y['C'],lambda r:True)
for cutoff in (12,1000):
 ids=[k for k in u if k in v and np.linalg.norm(d-u[k],axis=1).min()<cutoff];U,V=[np.array([w[k] for k in ids]) for w in (u,v)];R,e=Rotation.align_vectors(U-U.mean(0),V-V.mean(0));z=R.apply(coords(h)-V.mean(0))+U.mean(0);dist=cdist(z,d);print('fit',len(ids),e/np.sqrt(len(ids)), 'pairs <2', (dist<2).sum());print([(j[0],j[1],l[t.argmin()][1],round(float(t.min()),2)) for j,t in zip(h,dist) if j[0]=='ARG3' or t.min()<2])
mp=g.read_ccp4_map('density.ccp4',setup=True).grid;mp.normalize()
def level(d):return np.array([mp.interpolate_value(g.Position(*t)) for t in d])
rng=np.random.default_rng(123);rot=Rotation.random(1000,random_state=rng);q=np.array([level(r.apply(d-d.mean(0))+d.mean(0)).mean() for r in rot]);f=level(d);print('density',f.mean(),(f>1).sum(),list(zip([i[1] for i in l],f.round(2))),np.quantile(q,[.5,.95,1]),(q>=f.mean()).sum())
