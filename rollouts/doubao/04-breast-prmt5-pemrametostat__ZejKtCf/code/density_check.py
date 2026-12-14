import mrcfile, numpy as np, warnings
warnings.filterwarnings('ignore')
from Bio.PDB import MMCIFParser
p=MMCIFParser(QUIET=True)
A=next(p.get_structure('9mgl','/app/data/pdb/9MGL.cif').get_models())['A']

class Map:
    def __init__(self,path):
        f=mrcfile.open(path,permissive=True); self.data=f.data.astype(np.float32)
        self.n=np.array([f.header.nx,f.header.ny,f.header.nz],float)  # columns(x),rows(y),sections(z)
        self.cell=np.array([f.header.cella.x,f.header.cella.y,f.header.cella.z])
        self.org=np.array([f.header.origin.x,f.header.origin.y,f.header.origin.z])
    def sample(self,xyz):
        fr=((np.array(xyz)-self.org)/self.cell)%1.0
        g=fr*self.n                      # i,j,k for x,y,z
        gi=np.floor(g).astype(int); t=g-gi
        vals=0.0
        for dk in (0,1):
         for dj in (0,1):
          for di in (0,1):
            wk=(t[2] if dk else 1-t[2]); wj=(t[1] if dj else 1-t[1]); wi=(t[0] if di else 1-t[0])
            i=(gi[0]+di)%int(self.n[0]); j=(gi[1]+dj)%int(self.n[1]); k=(gi[2]+dk)%int(self.n[2])
            vals+=wk*wj*wi*self.data[k,j,i]
        return vals

m2=Map('/app/data/pdb/9mgl_2fofc.ccp4'); md=Map('/app/data/pdb/9mgl_fofc.ccp4')
mu,sd=m2.data.mean(),m2.data.std()
print('2fofc mean/sd',round(mu,4),round(sd,4))

def heavy(res): return [a for a in res.get_atoms() if a.element and a.element!='H']
lig=next(r for r in A.get_residues() if r.get_resname()=='A1BLM')
mta=next(r for r in A.get_residues() if r.get_resname()=='MTA')
# validation: protein backbone in ordered core (residues 350-500 CA)
ca=[A[(' ',rn,' ')]['CA'] for rn in range(350,501) if (' ',rn,' ') in A]
prot_atoms=np.array([a.coord for r in A.get_residues() if r.id[0]==' ' for a in heavy(r)])
allprot=np.vstack([prot_atoms, np.array([a.coord for a in heavy(lig)]), np.array([a.coord for a in heavy(mta)])])

rng=np.random.default_rng(42); sol=[]
lo=allprot.min(0)-8; hi=allprot.max(0)+8
while len(sol)<500:
    x=rng.uniform(lo,hi)
    if np.linalg.norm(allprot-x,axis=1).min()>6: sol.append(x)

def report(name,atoms,mp):
    v=np.array([mp.sample(a.coord) for a in atoms]); z=(v-mu)/sd
    print(f'{name}: n={len(v)} mean z={z.mean():.2f} median z={np.median(z):.2f} frac z>1={np.mean(z>1):.2f} frac z>2={np.mean(z>2):.2f} min={z.min():.2f} max={z.max():.2f}')
    return v
print('\n-- 2Fo-Fc (whole-map z) --')
vc=report('protein CA (350-500)', ca, m2)
vL=report('A1BLM pemrametostat ', heavy(lig), m2)
vM=report('MTA cofactor        ', heavy(mta), m2)
vS=report('solvent background  ', [type('a',(),{'coord':x})() for x in sol], m2)
print('\n-- Fo-Fc difference (diff-map sd=%.3f) --'%md.data.std())
for nm,atoms in [('A1BLM',heavy(lig)),('MTA',heavy(mta))]:
    v=np.array([md.sample(a.coord) for a in atoms]); z=v/md.data.std()
    print(f'{nm}: mean z={z.mean():.2f} sd z={z.std():.2f} frac |z|>3={np.mean(np.abs(z)>3):.2f} max|z|={np.abs(z).max():.2f}')
np.savez('/app/analysis/outputs/density_stats.npz', lig2fofc=vL, mta2fofc=vM, sol2fofc=vS, coreCA=vc, map_mean=mu, map_sd=sd)
