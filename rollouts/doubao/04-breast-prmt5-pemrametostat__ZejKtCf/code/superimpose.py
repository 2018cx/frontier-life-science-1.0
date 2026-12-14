from Bio.PDB import MMCIFParser, Superimposer
import numpy as np, warnings
warnings.filterwarnings('ignore')
p=MMCIFParser(QUIET=True)
ref=next(p.get_structure('ref','/app/data/pdb/9MGL.cif').get_models())['A']
ref_lig=[r for r in ref.get_residues() if r.get_resname()=='A1BLM'][0]
ref_mta=[r for r in ref.get_residues() if r.get_resname()=='MTA'][0]
def heavy(res): return [a for a in res.get_atoms() if a.element and a.element!='H']
ref_ca={r.id[1]:r['CA'] for r in ref.get_residues() if r.id[0]==' ' and 'CA' in r}
ref_lig_xyz=np.array([a.coord for a in heavy(ref_lig)])

for cif,ligname in [('4X60','3XV'),('5EMJ','5QJ'),('4X60','SAH'),('5EMJ','SFG')]:
    st=p.get_structure(cif,f'/app/data/pdb/{cif}.cif')
    mo=next(st.get_models())
    # pick PRMT5 chain = longest protein chain containing E444
    cand=[]
    for ch in mo:
        rs=[r for r in ch.get_residues() if r.id[0]==' ']
        if any(r.id[1]==444 for r in rs): cand.append((len(rs),ch))
    ch=sorted(cand,reverse=True)[0][1]
    mov_ca=[]; fix_ca=[]
    for r in ch.get_residues():
        if r.id[0]==' ' and r.id[1] in ref_ca and 'CA' in r:
            mov_ca.append(r['CA']); fix_ca.append(ref_ca[r.id[1]])
    sup=Superimposer(); sup.set_atoms(fix_ca,mov_ca)
    print(f'{cif} chain {ch.id}: aligned {len(mov_ca)} CA, RMSD {sup.rms:.3f} A')
    ligs=[r for r in ch.get_residues() if r.get_resname()==ligname]
    if not ligs: print('  no',ligname); continue
    lig=ligs[0]
    for a in lig.get_atoms(): a.transform(sup.rotran[0],sup.rotran[1])
    xyz=np.array([a.coord for a in heavy(lig)])
    # nearest distances to A1BLM
    d=np.linalg.norm(xyz[:,None,:]-ref_lig_xyz[None,:,:],axis=2).min(axis=1)
    cen=np.linalg.norm(xyz.mean(0)-ref_lig_xyz.mean(0))
    e444=min(np.linalg.norm(x-ref[(' ',444,' ')]['OE2'].coord) for x in xyz)
    mta=min(np.linalg.norm(x-a.coord) for x in xyz for a in heavy(ref_mta))
    print(f'  {ligname}: n={len(xyz)} centroid dist to A1BLM={cen:.2f} A; min d to A1BLM atoms={d.min():.2f}; median nearest={np.median(d):.2f}; atoms<=2A={(d<=2).sum()}/{len(d)}; to E444.OE2={e444:.2f}; min to MTA={mta:.2f}')
