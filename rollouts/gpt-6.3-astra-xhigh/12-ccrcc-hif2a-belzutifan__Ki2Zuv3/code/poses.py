"""Score top-ranked poses for geometry. Do not select by similarity to the crystal."""
from coords import *
from structure import substrate, write
from dock import root,seeds
import pandas as pd

def poses(p,c,seed):
    filepath=root/f'{p}_{c}_{seed}.pdbqt';src=Chem.MolFromMolFile(str(root/f'{c}.mol'),removeHs=True)
    code_to_ref={code:k for k,(ch,code) in pairs.items() if code}
    q=code_to_ref[c]; ref=ccd_mol(c,ligand(q)); matches=src.GetSubstructMatches(ref,uniquify=False,useChirality=True)
    assert matches and src.GetNumAtoms()==ref.GetNumAtoms()
    _,__,tx=fit(q,p)
    target=tx(ref.GetConformer().GetPositions())
    ref_res=set(i for i,r in domain(q).items() if cdist(xyz(r),ref.GetConformer().GetPositions()).min()<=4)
    for i,chunk in enumerate(filepath.read_text().split('MODEL ')[1:],1):
        lines=chunk.splitlines();score=float(next(r for r in lines if r.startswith('REMARK VINA RESULT')).split()[3]);ids=[int(f) for line in lines if line.startswith('REMARK INDEX MAP ') for f in line.split()[3:]]
        mapping=dict(zip(ids[::2],ids[1::2])); points={int(r[6:11]):np.array([float(r[j:j+8]) for j in (30,38,46)]) for r in lines if r.startswith('ATOM')}
        pos=np.array([points[mapping[k+1]] for k in range(src.GetNumAtoms())]);assert len(pos)==len(target)
        rmsd,match=min((np.sqrt(np.mean(np.sum((pos[list(m)]-target)**2,axis=1))),m) for m in matches)
        best=pos[list(match)]
        stats,near=substrate(p,best)
        if i==1:
            probe=Chem.Mol(ref)
            for k,pt in enumerate(best):probe.GetConformer().SetAtomPosition(k,pt)
            Chem.AssignStereochemistryFrom3D(probe,replaceExistingTags=True);assert Chem.MolToInchiKey(probe)==Chem.MolToInchiKey(ref)
            Chem.MolToMolFile(probe,str(root/f'{p}_{c}_{seed}_top.mol'))
        yield dict(pdb=p,lig=c,seed=seed,rank=i,score=score,reference=q,reference_is_observed_here=(q==p),heavy_RMSD=rmsd,delta_centroid=np.linalg.norm(best.mean(0)-target.mean(0)),shared4=len(near(4)&ref_res),contact_res=','.join(map(str,sorted(near(4)))),**stats)

if __name__=='__main__':
    rows=[row for p,(ch,ref) in pairs.items() for c in ([ref,'72Q'] if ref and ref!='72Q' else ['72Q']) for seed in seeds for row in poses(p,c,seed)]
    write('poses',rows); first=pd.DataFrame([r for r in rows if r['rank']==1]);assert len(first)==21
    write('top',first);print(first.drop(columns=['contact_res','rank','R247','pos262','lt2','virtual_CB305']).round(4).to_string(index=False))
    print(first.groupby(['pdb','lig'])[['score','heavy_RMSD','shared4','minimum','H293','G323','virtual_CB323']].agg(['min','max']).round(4).to_string())
