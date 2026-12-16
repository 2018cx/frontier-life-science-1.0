"""Per-moiety buried surface area of osimertinib in each EGFR co-crystal.
Moieties are defined by SMARTS on the RCSB model SDF; the SDF atom order is identical
to the PDB HETATM order (verified below), so atom names can be assigned by index."""
import json, numpy as np, warnings
from rdkit import Chem
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley as SR
warnings.filterwarnings('ignore')

MOIETIES = {
 'indole'            : 'n1ccc2ccccc21',
 'pyrimidine'        : 'c1ccnc(n1)',
 'methoxy'           : '[OX2][CH3]',
 'dimethylaminoethyl': 'N(C)CCN(C)C',
 'acrylamide'        : 'C=CC(=O)N',
}
ids=json.load(open('data/osimertinib_pdb_ids.json'))
parser=PDBParser(QUIET=True)
res={}
for pid in ids:
    st=parser.get_structure(pid, f'data/pdb/{pid}.pdb'); mdl=st[0]
    sdf=Chem.MolFromMolFile(f'data/pdb/{pid}_YY3_model.sdf', removeHs=True)
    sdf_el=[a.GetSymbol() for a in sdf.GetAtoms()]
    # pick the ATP-site copy: YY3 closest to Met793 CA
    best=None
    for ch in mdl:
        for r in ch:
            if r.resname.strip()!='YY3': continue
            for ch2 in mdl:
                r793=[x for x in ch2 if x.id[1]==793 and 'CA' in [a.name for a in x]]
                if r793:
                    d=min(float(np.linalg.norm(a.coord-r793[0]['CA'].coord)) for a in r)
                    if best is None or d<best[0]: best=(d,r,ch2)
    d,lig,pch=best
    heavy=[a for a in lig if a.element!='H']
    assert [a.element for a in heavy]==sdf_el, pid
    names=[a.name for a in heavy]
    sr=SR(); sr.compute(lig, level='A'); free={a.name:a.sasa for a in lig}
    for a in lig: a.sasa=0
    sr2=SR(); sr2.compute(pch, level='A'); bound={a.name:a.sasa for a in lig}
    bynum={r.id[1]: r for r in pch if r.id[0]==' '}
    mo={}
    for k,sm in MOIETIES.items():
        patt=Chem.MolFromSmarts(sm); matches=sdf.GetSubstructMatches(patt)
        if not matches: mo[k]=None; continue
        idx=max(matches, key=len)
        nm=[names[i] for i in idx]
        f=sum(free[n] for n in nm); b=sum(bound[n] for n in nm)
        mo[k]=dict(atoms=nm, sasa_free=round(f,1), sasa_bound=round(b,1),
                   buried_fraction=round(1-b/f,3) if f>0 else None)
    # indole <-> gatekeeper distance
    ind=[a for a in heavy if a.name in (mo['indole']['atoms'] if mo.get('indole') else [])]
    gate=bynum.get(790)
    d_ind_gate=min(float(np.linalg.norm(a.coord-b.coord)) for a in ind for b in gate) if ind and gate else None
    res[pid]=dict(dist_to_M793=round(d,2), moieties=mo,
                  res790=gate.resname.strip() if gate else None,
                  res858=bynum[858].resname.strip() if 858 in bynum else None,
                  res797=bynum[797].resname.strip() if 797 in bynum else None,
                  indole_gatekeeper_dist=round(d_ind_gate,2) if d_ind_gate else None)
    print(f"{pid:6s} 790={res[pid]['res790']:3s} 858={res[pid]['res858']:3s} 797={res[pid]['res797']:3s} "
          f"indole-gate={res[pid]['indole_gatekeeper_dist']:5.2f} | " +
          '  '.join(f"{k}:{'n/a' if v is None else v['buried_fraction']}" for k,v in mo.items()))
json.dump(res, open('out/moiety_burial.json','w'), indent=1)
