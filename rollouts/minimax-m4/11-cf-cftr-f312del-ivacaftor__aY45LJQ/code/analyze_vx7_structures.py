from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.SASA import ShrakeRupley
import numpy as np, json, math
from pathlib import Path

def vals(d,key):
    x=d.get(key,[])
    return x if isinstance(x,list) else [x]

def analyze(pid):
    path=f'/app/analysis/{pid}.cif'
    d=MMCIF2Dict(path)
    parser=MMCIFParser(QUIET=True)
    s=parser.get_structure(pid,path)
    model=s[0]
    ligs=[r for c in model for r in c if r.resname=='VX7']
    assert len(ligs)==1
    lig=ligs[0]
    lig_atoms=[a for a in lig.get_atoms() if a.element!='H']
    rows=[]
    for chain in model:
        for r in chain:
            if r is lig or r.id[0]!=' ': continue
            atoms=[a for a in r.get_atoms() if a.element!='H']
            if not atoms: continue
            pairs=[]
            for a in atoms:
                for la in lig_atoms:
                    dist=float(np.linalg.norm(a.coord-la.coord))
                    pairs.append((dist,a.name,la.name))
            if pairs:
                m=min(pairs)
                rows.append({'chain':chain.id,'resname':r.resname,'resseq':r.id[1],'min_distance_A':m[0],'protein_atom':m[1],'ligand_atom':m[2],
                             'n_atom_pairs_le_4A':sum(x[0]<=4 for x in pairs),'n_atom_pairs_le_5A':sum(x[0]<=5 for x in pairs)})
    rows.sort(key=lambda x:x['min_distance_A'])
    res4=sorted({(x['chain'],x['resname'],x['resseq']) for x in rows if x['min_distance_A']<=4})
    res5=sorted({(x['chain'],x['resname'],x['resseq']) for x in rows if x['min_distance_A']<=5})
    f312=[x for x in rows if x['chain']=='A' and x['resseq']==312]
    # SASA: ligand alone, protein alone, complex; report ligand burial
    sr=ShrakeRupley()
    # protein-only copy not trivial; compute atom SASA in complex then isolate ligand coordinates by fresh structures
    def fresh():
        return parser.get_structure(pid+'_x',path)[0]
    mcomplex=fresh(); lc=[r for c in mcomplex for r in c if r.resname=='VX7'][0]
    sr.compute(mcomplex,level='A')
    lig_complex_sasa=sum(a.sasa for a in lc.get_atoms())
    mlig=fresh(); keep=[r for c in mlig for r in c if r.resname=='VX7'][0]
    for c in list(mlig):
        for r in list(c):
            if r is not keep: c.detach_child(r.id)
    sr.compute(mlig,level='A')
    lig_free_sasa=sum(a.sasa for a in keep.get_atoms())
    resolution=None
    for key in ['_em_3d_reconstruction.resolution','_refine.ls_d_res_high']:
        if key in d and vals(d,key)[0] not in (None,'?','.'):
            resolution=vals(d,key)[0]
            break
    entity_details=vals(d,'_entity.details')
    entity_mut=vals(d,'_entity.pdbx_mutation')
    seq=vals(d,'_entity_poly.pdbx_seq_one_letter_code_can')
    out={'entry':pid,'resolution_A':resolution,'ligand_atoms_heavy':len(lig_atoms),
         'ligand_free_SASA_A2':lig_free_sasa,'ligand_complex_SASA_A2':lig_complex_sasa,
         'ligand_buried_fraction':1-lig_complex_sasa/lig_free_sasa,
         'contacts_le_4A_residues':res4,'contacts_le_5A_residues':res5,
         'F312':f312,'entity_mutation':entity_mut,'entity_details':entity_details,
         'polymer_sequence_lengths':[len(x.replace('\n','').replace(' ','')) for x in seq],
         'all_contact_rows':rows}
    return out

out=[analyze(x) for x in ['6O2P','8EIQ']]
Path('/app/analysis/vx7_structure_contacts.json').write_text(json.dumps(out,indent=1))
for x in out:
 print('\n###',x['entry'],'resolution',x['resolution_A'])
 print('entity mutation',x['entity_mutation'])
 print('entity details',x['entity_details'])
 print('sequence lengths',x['polymer_sequence_lengths'])
 print('ligand heavy atoms',x['ligand_atoms_heavy'])
 print('ligand SASA free/complex/buried',round(x['ligand_free_SASA_A2'],2),round(x['ligand_complex_SASA_A2'],2),round(x['ligand_buried_fraction'],3))
 print('residues <=4A',x['contacts_le_4A_residues'])
 print('residues <=5A',x['contacts_le_5A_residues'])
 print('F312',x['F312'])
