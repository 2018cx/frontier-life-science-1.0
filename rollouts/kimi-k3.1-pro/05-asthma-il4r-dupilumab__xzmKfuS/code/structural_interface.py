"""Direct, protein-only contacts and steric masking in deposited complexes.
6WGL antibody chains A/B and IL4R C; ligand chains A in 3BPN (IL4) and 3BPO
(IL13), each with receptor B. Only identical observed residues at matching
numbers are used in the fit. Those axes match despite terminal/modeled variants.
"""
import json
from pathlib import Path
import gemmi
import numpy as np
import pandas as pd

ROOT=Path('/app')
AA={'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'}


def read(pdb):
    structure=gemmi.read_structure(str(ROOT/'data/raw'/f'{pdb}.cif'))
    structure.remove_hydrogens()
    return structure[0]


def label(r):return f'{r.name}{r.seqid.num}'
def letter(r):return gemmi.find_tabulated_residue(r.name).one_letter_code.upper()
def d(r,chain):return min(a.pos.dist(b.pos) for a in r for s in chain for b in s)
def dchain(left,right):return min(a.pos.dist(b.pos) for l in left for a in l for r in right for b in r)

rows=[];interface={}
for pdb,partners,receptor in [('6WGL',{'dupilumab_heavy':'A','dupilumab_light':'B'},'C'),('3BPN',{'IL4':'A'},'B'),('3BPO',{'IL13':'A'},'B')]:
    model=read(pdb)
    for partner,chain in partners.items():
        contact=[]
        for r in model[receptor]:
            if r.name not in AA:continue
            distance=d(r,model[chain])
            if distance<=5.0:
                rows.append({'pdb':pdb,'partner':partner,'side':'receptor','residue':label(r),'minimum_heavy_atom_distance_A':distance})
            if distance<=4.0:contact.append(label(r))
        minimum=dchain(model[chain],model[receptor])
        print('CONTACT',pdb,partner,'number receptor protein residues <=4A',len(contact),'global minimum heavy-atom A',minimum,'residues',contact,flush=True)
        interface[pdb+'_'+partner]={'receptor_contacts':contact,'minimum_A':minimum}

# Independent ligand superpositions to the antibody receptor. Similar terminal
# constructs mean not every deposited residue is reference IL4R; identical matches only.
ab=read('6WGL')
for pdb in ['3BPN','3BPO']:
    model=read(pdb)
    r_by_auth={r.seqid.num:r for r in ab['C'] if r.name in AA}
    s_by_auth={r.seqid.num:r for r in model['B'] if r.name in AA}
    matches=[(r_by_auth[n],s_by_auth[n]) for n in sorted(set(r_by_auth)&set(s_by_auth))
             if letter(r_by_auth[n])==letter(s_by_auth[n])
             and r_by_auth[n].get_ca() is not None and s_by_auth[n].get_ca() is not None]
    transformed=np.array([[y.get_ca().pos.x,y.get_ca().pos.y,y.get_ca().pos.z] for x,y in matches])
    reference=np.array([[x.get_ca().pos.x,x.get_ca().pos.y,x.get_ca().pos.z] for x,y in matches])
    fit=gemmi.superpose_positions([x.get_ca().pos for x,y in matches],[y.get_ca().pos for x,y in matches])
    rotation=np.array(fit.transform.mat.tolist());translation=np.array(fit.transform.vec.tolist())
    residual=np.sqrt(np.mean(np.sum((transformed@rotation.T+translation-reference)**2,axis=1)))
    assert fit.count>=170 and abs(residual-fit.rmsd)<1e-6
    # Transform every atom as a rigid-body operation (no altered model coordinates).
    for chain in model:
        for residue in chain:
            for atom in residue:
                xyz=np.array([atom.pos.x,atom.pos.y,atom.pos.z])
                atom.pos=gemmi.Position(*(rotation@xyz+translation))
    fab_minimum=min(dchain(ab['A'],model['A']),dchain(ab['B'],model['A']))
    ab_contacts=set();ligand_contacts=set();overlap=[]
    for raw,ligand_receptor in matches:
        ab_distance=min(d(raw,ab['A']),d(raw,ab['B']))
        lig_distance=d(ligand_receptor,model['A'])
        if ab_distance<=4.0:ab_contacts.add(label(raw))
        if lig_distance<=4.0:ligand_contacts.add(label(raw))
        if ab_distance<=4.0 and lig_distance<=4.0:overlap.append(label(raw))
    # For 3BPN, Cys182 is a construct substitution, so the ligand contact is
    # recorded separately and excluded from the canonical-residue overlap.
    substitutions=[{'antibody_reference':label(x),'ligand_construct':label(y),'auth':n}
                   for n,x in r_by_auth.items() if n in s_by_auth for y in [s_by_auth[n]] if x.name!=y.name]
    all_ligand_contacts=[label(r_by_auth[n]) for n in sorted(r_by_auth)
                       if n in s_by_auth and d(s_by_auth[n],model['A'])<=4.0]
    print('ALIGNED',pdb,'n CA',fit.count,'RMSD A',fit.rmsd,'Fab-to-ligand minimum heavy-atom A',fab_minimum,
          'Fab/ligand shared contact on reference residues',overlap,flush=True)
    interface[pdb]={'n_ca':fit.count,'rmsd_A':fit.rmsd,'minimum_Fab_to_ligand_A':fab_minimum,
                    'antibody_contact_reference_residues':sorted(ab_contacts),
                    'ligand_contact_residues_identical_to_antibody_titr':sorted(ligand_contacts),
                    'all_ligand_contacts_at_antibody_number':all_ligand_contacts,
                    'overlap':overlap,'ligand_construct_substitutions':substitutions}

pd.DataFrame(rows).to_csv(ROOT/'data/intermediate/structural_contacts.tsv',sep='\t',index=False)
(ROOT/'data/intermediate/structural_summary.json').write_text(json.dumps(interface,indent=2))
