import gemmi, gzip, numpy as np, json
from rdkit import Chem
from rdkit.Chem import AllChem
PATH='/app/analysis/pdb/{}.cif.gz'
def v(a): return np.array([a.pos.x,a.pos.y,a.pos.z])
# 1) oxypurinol reference pose from 3BDJ (chain A), Mo position
s=gemmi.read_structure(PATH.format('3BDJ'))
mo=oxy=None
for ch in s[0]:
    for res in ch:
        for a in res:
            if a.element==gemmi.Element('Mo') and ch.name=='A': mo=v(a)
        if res.het_flag=='H' and res.name=='141' and ch.name=='A': oxy=res
print('3BDJ oxypurinol atoms:', [(a.name,a.element.name) for a in oxy])
# CCD identity
doc=gemmi.cif.read_string(gzip.open(PATH.format('3BDJ'),'rt').read())
for row in doc[0].find(['_chem_comp.id','_chem_comp.name','_chem_comp.formula']):
    if row[0]=='141': print('CCD 141:', row)
oxy_coords=np.array([v(a) for a in oxy]); oxy_elems=[a.element.name for a in oxy]
# 2) load allopurinol 3D SDF, embed if needed
m=next(iter(Chem.SDMolSupplier('/app/analysis/chem/allopurinol_2094_3d.sdf')))
m=Chem.AddHs(m); AllChem.EmbedMolecule(m,randomState=1) if m.GetNumConformers()==0 else None
conf=m.GetConformer(); pts=np.array([list(conf.GetAtomPosition(i)) for i in range(m.GetNumAtoms())])
elems=[a.GetSymbol() for a in m.GetAtoms()]
heavy=[(p,e) for p,e in zip(pts,elems) if e!='H']
# 3) Mo-centered Kabsch: allopurinol (10 heavy) onto oxypurinol (11), element-labeled NN assignment
oc=oxy_coords-mo
used=set(); P=[]; Q=[]
for p,e in heavy:
    cand=[(np.linalg.norm(p-q),j) for j,(q,eo) in enumerate(zip(oc,oxy_elems)) if eo==e and j not in used]
    if cand:
        d,j=min(cand); used.add(j); P.append(p); Q.append(oc[j])
P=np.array(P); Q=np.array(Q)
Pc=P-P.mean(0); Qc=Q-Q.mean(0)
H=Pc.T@Qc; U,S,Vt=np.linalg.svd(H); D=np.diag([1,1,np.sign(np.linalg.det(Vt.T@U.T))]); R=Vt.T@D@U.T
rmsd=np.sqrt(np.mean(np.sum((Pc@R.T-Qc)**2,1)))
# transform full allopurinol heavy atoms to Mo frame and measure Mo distance
allp=np.array([p for p,e in heavy]); alle=[e for p,e in heavy]
allT=(allp-allp.mean(0))@R.T + Q.mean(0)
mo_d=float(np.linalg.norm(allT,axis=1).min())
print(f'\nPREDICTION-ONLY allopurinol->oxypurinol(3BDJ) scaffold alignment: {len(P)} matched atoms, RMSD={rmsd:.2f} A')
print('predicted closest allopurinol atom-to-Mo distance: %.2f A (no measured allopurinol XOR complex exists)'%mo_d)
json.dump(dict(rmsd=float(rmsd),n_matched=len(P),pred_min_mo_dist=mo_d),
          open('/app/analysis/pdb/allopurinol_pose_prediction.json','w'),indent=1)
