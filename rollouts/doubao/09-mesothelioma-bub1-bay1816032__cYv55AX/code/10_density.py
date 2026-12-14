import gzip, math
import numpy as np, gemmi
from scipy.stats import zscore
S='/app/data/struct/'
# --- read structure factors ---
doc = gemmi.cif.read(S+'6F7B-sf.cif')
rblock = doc[0]
cell = gemmi.UnitCell(*[float(x) for x in rblock.find_value('_cell.length_').split()] ) if False else None
# cell values
vals={k:rblock.find_value(k) for k in ['_cell.length_a','_cell.length_b','_cell.length_c','_cell.angle_alpha','_cell.angle_beta','_cell.angle_gamma']}
cell=gemmi.UnitCell(float(vals['_cell.length_a']),float(vals['_cell.length_b']),float(vals['_cell.length_c']),
                    float(vals['_cell.angle_alpha']),float(vals['_cell.angle_beta']),float(vals['_cell.angle_gamma']))
sg=gemmi.SpaceGroup(19)  # P 21 21 21, matches the 4 _symmetry_equiv ops
print('cell:',cell,'spacegroup:',sg.hm, 'ops:', len(sg.operations()))
names=['_refln.index_h','_refln.index_k','_refln.index_l','_refln.F_meas_au','_refln.F_meas_sigma_au','_refln.status']
col={name:list(rblock.find_loop(name)) for name in names}
hkl=np.array([[int(col['_refln.index_h'][i]),int(col['_refln.index_k'][i]),int(col['_refln.index_l'][i])] for i in range(len(col['_refln.index_h']))])
Fobs=np.array([float(x) if x not in ('?','.') else np.nan for x in col['_refln.F_meas_au']])
sig=np.array([float(x) if x not in ('?','.') else np.nan for x in col['_refln.F_meas_sigma_au']])
ok=~np.isnan(Fobs)
hkl,Fobs,sig=hkl[ok],Fobs[ok],sig[ok]
hkl=np.vstack([hkl,-hkl]); Fobs=np.tile(Fobs,2); sig=np.tile(sig,2)  # Friedel mates (acentric, no anomalous)
print('reflections with Fobs:',len(Fobs),'d_high =', rblock.find_value('_diffrn_reflns.pdbx_d_res_high'))

# --- grid setup ---
nu,nv,nw=54,64,128  # >= 2*hmax+1 on each axis; spacing <=0.97 A
print('grid:',nu,nv,nw)
# --- model atoms ---
st=gemmi.read_pdb('/tmp/6f7b.pdb')
st.cell=cell
def gather(omit_lig=False):
    atoms=[]
    for model in st:
        for chain in model:
            for res in chain:
                if omit_lig and res.name=='CVQ': continue
                for a in res:
                    if a.element.name=='X' or res.name=='HOH': continue
                    atoms.append((a.pos, a.element.atomic_number, a.b_iso, a.occ))
    return atoms
def model_density(atoms):
    rho=np.zeros((nu,nv,nw),dtype=np.float64)
    ops=list(sg.operations())
    rng=np.random.default_rng(3)
    for pos,Z,b,occ in atoms:
        width=max(0.7, math.sqrt(max(b,5.0))/(2*math.pi))  # approximate gaussian sigma in A
        rcut=2.5
        fr0=cell.fractionalize(pos)
        for op in ops:
            xyz=op.apply_to_xyz([fr0.x,fr0.y,fr0.z])
            cx,cy,cz=(xyz[0]%1)*nu,(xyz[1]%1)*nv,(xyz[2]%1)*nw
            r=max(1,int(rcut/ (cell.a/nu)))
            for i in range(int(cx)-r,int(cx)+r+1):
                for j in range(int(cy)-r,int(cy)+r+1):
                    for k in range(int(cz)-r,int(cz)+r+1):
                        dx=((i/nu)-xyz[0]+0.5)%1-0.5; dy=((j/nv)-xyz[1]+0.5)%1-0.5; dz=((k/nw)-xyz[2]+0.5)%1-0.5
                        d=math.sqrt((cell.a*dx)**2+(cell.b*dy)**2+(cell.c*dz)**2)
                        if d<=rcut: rho[i%nu,j%nv,k%nw]+=occ*Z*math.exp(-0.5*(d/width)**2)
    return rho
def map_from_phases(rho_atoms, tag):
    rho=model_density(rho_atoms)
    Fc=np.fft.fftn(rho)
    # phases at observed hkl
    phi=np.zeros(len(hkl))
    for idx,(h,k,l) in enumerate(hkl):
        phi[idx]=np.angle(Fc[h%nu,k%nv,l%nw])
    fgrid=np.zeros((nu,nv,nw),dtype=complex)
    w=np.where(sig>0, 1.0, 1.0)  # equal weights; sigma weighting optional
    for (h,k,l),f,ph in zip(hkl,Fobs,phi):
        fgrid[h%nu,k%nv,l%nw]=f*complex(math.cos(ph),math.sin(ph))
    m=np.real(np.fft.ifftn(fgrid))*nu*nv*nw
    return m
all_at=gather(omit_lig=False); prot_at=gather(omit_lig=True)
print('atoms all/protein-only:',len(all_at),len(prot_at))
m_full=map_from_phases(all_at,'full')
m_omit=map_from_phases(prot_at,'omit')
np.save('/app/analysis/map_omit.npy', m_omit)

# ligand positions
cvq=[a for model in st for ch in model for res in ch if res.name=='CVQ' for a in res]
prot=[a for model in st for ch in model for res in ch if res.het_flag=='A' for a in res if a.name=='CA']
def sample(m, atoms):
    vals=[]
    for a in atoms:
        fr=cell.fractionalize(a.pos)
        i,j,k=int(round(fr.x*nu))%nu,int(round(fr.y*nv))%nv,int(round(fr.z*nw))%nw
        vals.append(m[i,j,k])
    return np.array(vals)
rng=np.random.default_rng(11)
def solvent_samples(m,n=300):
    out=[]
    while len(out)<n:
        i,j,k=rng.integers(0,nu),rng.integers(0,nv),rng.integers(0,nw)
        fr=gemmi.Fractional(i/nu,j/nv,k/nw); pos=cell.orthogonalize(fr)
        if all(np.linalg.norm(np.array(pos.tolist())-np.array(a.pos.tolist()))>5.0 for a in prot): out.append(m[i,j,k])
    return np.array(out)
for tag,m in [('full-model phased',m_full),('ligand-OMIT phased',m_omit)]:
    lv=sample(m,cvq); pv=sample(m,prot); sv=solvent_samples(m)
    z=(lv.mean()-sv.mean())/sv.std()
    print(f'\n{tag}: CVQ atom mean map={lv.mean():.2f} (sd {lv.std():.2f}); protein CA mean={pv.mean():.2f}; solvent mean={sv.mean():.2f} sd={sv.std():.2f}; CVQ z vs solvent={z:.2f}')
# real-space correlation at ligand: omit map vs full-map ligand values
lv_o=sample(m_omit,cvq); lv_f=sample(m_full,cvq)
from scipy.stats import pearsonr
print('omit-vs-full map correlation across CVQ atoms: r=%.3f p=%.2e' % pearsonr(lv_o,lv_f))
# control: random pseudo-ligand blobs in solvent under omit map
ctrl_z=[]
for _ in range(200):
    i,j,k=rng.integers(0,nu),rng.integers(0,nv),rng.integers(0,nw)
    fr=gemmi.Fractional(i/nu,j/nv,k/nw); pos=cell.orthogonalize(fr)
    if all(np.linalg.norm(np.array(pos.tolist())-np.array(a.pos.tolist()))>6.0 for a in prot):
        blob=[m_omit[(i+di)%nu,(j+dj)%nv,(k+dk)%nw] for di in (-1,0,1) for dj in (-1,0,1) for dk in (-1,0,1)]
        sv=solvent_samples(m_omit,200)
        ctrl_z.append((np.mean(blob)-sv.mean())/sv.std())
lv=sample(m_omit,cvq); sv=solvent_samples(m_omit)
obs_z=(lv.mean()-sv.mean())/sv.std()
ctrl_z=np.array(ctrl_z)
print('omit-map CVQ z=%.2f; random-blob null mean=%.2f sd=%.2f; empirical p=%.4f' % (obs_z, ctrl_z.mean(), ctrl_z.std(), (ctrl_z>=obs_z).mean()))
