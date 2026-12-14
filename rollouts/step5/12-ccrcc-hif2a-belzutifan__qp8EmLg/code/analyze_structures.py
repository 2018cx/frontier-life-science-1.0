from pathlib import Path
import csv, json, math
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Data.PDBData import protein_letters_3to1
from Bio.Align import PairwiseAligner
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

ROOT=Path('/app/analysis/structures')

def json_read(name):
    return json.loads((ROOT/name).read_text())

def seq(acc):
    return json_read(f'UniProt_{acc}.json')['sequence']['value']

human=seq('Q99814')
mouse=seq('P97481')

def aligner():
    a=PairwiseAligner()
    a.mode='global'
    a.match_score=2.0
    a.mismatch_score=-1.0
    a.open_gap_score=-5.0
    a.extend_gap_score=-0.5
    return a

def map_positions(reference, query):
    aln=aligner().align(reference,query)[0]
    q_to_r={}
    for i in range(aln.coordinates.shape[1]-1):
        rs,re=aln.coordinates[0,i:i+2]
        qs,qe=aln.coordinates[1,i:i+2]
        for offset in range(re-rs):
            q_to_r[int(qs+offset)]=int(rs+offset)
    return q_to_r,aln

entity_to_human={}
entity_to_mouse={}
for pdb,entity,acc,ref,mapping in [
    ('7W80',2,'P97481',mouse,'entity_to_mouse'),
    ('5TBM',1,'Q99814',human,'entity_to_human'),
]:
    poly=json_read(f'{pdb}.polymer{entity}.json')
    eseq=poly['entity_poly']['pdbx_seq_one_letter_code_can']
    m,_=map_positions(ref,eseq)
    globals()[mapping]=m

mouse_to_human,_=map_positions(mouse,human)
human_to_mouse,_=map_positions(human,mouse)

def atoms_for(pdb):
    d=MMCIF2Dict(str(ROOT/f'{pdb}.cif.cif'))
    keys=[k for k in d if k.startswith('_atom_site.')]
    rows=[]
    for vals in zip(*(d[k] for k in keys)):
        row=dict(zip([k.split('.',1)[1] for k in keys],vals))
        if row['pdbx_PDB_model_num']!='1':
            continue
        if row['label_alt_id'] not in ('.','?','A','1'):
            continue
        row['xyz']=np.array([float(row['Cartn_x']),float(row['Cartn_y']),float(row['Cartn_z'])])
        row['occupancy']=float(row['occupancy'])
        row['B']=float(row['B_iso_or_equiv'])
        rows.append(row)
    return rows

all_contacts=[]
summaries={}
for pdb,target_label,ligand_label,target_ref,target_map,human_map in [
    ('7W80','B','C','P97481',entity_to_mouse,mouse_to_human),
    ('5TBM','A','C','Q99814',entity_to_human,None),
]:
    atoms=atoms_for(pdb)
    target=[a for a in atoms if a['label_asym_id']==target_label and a['type_symbol']!='H']
    ligand=[a for a in atoms if a['label_asym_id']==ligand_label and a['type_symbol']!='H']
    partner_label='A' if pdb=='7W80' else 'B'
    partner=[a for a in atoms if a['label_asym_id']==partner_label and a['type_symbol']!='H']
    # Atom-pair contacts; no alternative-location double counting.
    pairs=[]
    for la in ligand:
        for ta in target:
            dist=float(np.linalg.norm(la['xyz']-ta['xyz']))
            if dist<=4.0:
                pairs.append((la,ta,dist))
    partner_pairs=[]
    for la in ligand:
        for pa in partner:
            dist=float(np.linalg.norm(la['xyz']-pa['xyz']))
            if dist<=4.0:
                partner_pairs.append((la,pa,dist))
    # Residue-level contacts.
    residues={}
    for la,ta,dist in pairs:
        key=(ta['label_seq_id'],ta['auth_seq_id'],ta['label_comp_id'])
        residues.setdefault(key,[]).append((la,ta,dist))
    for (label_seq,auth_seq,comp),ps in residues.items():
        refpos=int(auth_seq)
        reference_seq=mouse if target_ref=='P97481' else human
        if reference_seq[refpos-1] != protein_letters_3to1[comp]:
            raise ValueError(f'{pdb} numbering mismatch: {comp}{refpos} vs {reference_seq[refpos-1]}')
        hpos=(human_map.get(refpos-1)+1) if human_map else refpos
        hcomp=human[hpos-1] if hpos else '?'
        all_contacts.append({
            'pdb':pdb,'ligand':ligand[0]['label_comp_id'],'target_chain':target_label,
            'target_label_seq_id':label_seq,'target_auth_seq_id':auth_seq,'target_comp':comp,
            'reference_accession':target_ref,'reference_residue':refpos,
            'human_residue':hpos,'human_comp':hcomp,
            'min_distance_A':min(x[2] for x in ps),
            'heavy_atom_pairs_le_4A':len(ps),
            'protein_atoms_in_contact':','.join(sorted(set(x[1]['label_atom_id'] for x in ps))),
            'ligand_atoms_in_contact':','.join(sorted(set(x[0]['label_atom_id'] for x in ps))),
        })
    summaries[pdb]={
        'target_chain':target_label,'ligand_chain':ligand_label,'ligand':ligand[0]['label_comp_id'],
        'ligand_atoms_heavy':len(ligand),
        'ligand_occupancy_min':min(a['occupancy'] for a in ligand),
        'ligand_occupancy_max':max(a['occupancy'] for a in ligand),
        'ligand_B_mean':float(np.mean([a['B'] for a in ligand])),
        'ligand_B_min':min(a['B'] for a in ligand),
        'ligand_B_max':max(a['B'] for a in ligand),
        'target_heavy_atoms':len(target),'ligand_target_pairs_le_4A':len(pairs),
        'ligand_partner_pairs_le_4A':len(partner_pairs),
        'contact_residues':len(residues),
        'contact_residue_min_distance_A':min((x[2] for x in pairs),default=None),
        'contact_residues_list':[f'{k[2]}{k[1]}' for k in sorted(residues,key=lambda x:min(y[2] for y in residues[x]))],
    }

with (ROOT/'structural_contacts.tsv').open('w',newline='') as handle:
    fields=list(all_contacts[0])
    w=csv.DictWriter(handle,fieldnames=fields,delimiter='\t'); w.writeheader(); w.writerows(all_contacts)

# Sequence identity over aligned PAS-B positions.
aln_hm=aligner().align(mouse,human)[0]
domain_pairs=[]
for i in range(aln_hm.coordinates.shape[1]-1):
    ms,me=aln_hm.coordinates[0,i:i+2]
    hs,he=aln_hm.coordinates[1,i:i+2]
    for off in range(me-ms):
        mp=ms+off; hp=hs+off
        if 229<=mp<300 and 229<=hp<300:
            domain_pairs.append((mp,hp,mouse[mp]==human[hp]))
summaries['PASB_alignment']={
    'human_domain_1based':'230-300','mouse_domain_1based':'230-300',
    'aligned_pairs':len(domain_pairs),'identical':sum(x[2] for x in domain_pairs),
    'identity':sum(x[2] for x in domain_pairs)/len(domain_pairs),
    'differences':[(int(mp+1),int(hp+1),mouse[mp],human[hp]) for mp,hp,same in domain_pairs if not same],
}
# Full-length identity across all aligned positions.
aligned=[(mouse[ms+o],human[hs+o]) for i in range(aln_hm.coordinates.shape[1]-1) for ms,me in [aln_hm.coordinates[0,i:i+2]] for hs,he in [aln_hm.coordinates[1,i:i+2]] for o in range(me-ms)]
summaries['full_length_alignment']={'aligned_positions':len(aligned),'identical':sum(a==b for a,b in aligned),'identity':sum(a==b for a,b in aligned)/len(aligned)}
# Pocket residue conservation.
pocket=[]
for c in all_contacts:
    if c['pdb']=='7W80':
        pocket.append((c['reference_residue'],c['human_residue'],protein_letters_3to1[c['target_comp']],c['human_comp']))
summaries['7W80_contact_pocket']={'residues':pocket,'identical':sum(a==b for _,_,a,b in pocket),'total':len(pocket)}

# Chemical identity from PDB CCD descriptors.
chem={}
for comp in ['72Q','79A']:
    d=json_read(f'{comp}.json')
    chem[comp]={'name':d['chem_comp']['name'],'formula':d['chem_comp']['formula'],'InChIKey':d['rcsb_chem_comp_descriptor']['InChIKey'],'SMILES_stereo':d['rcsb_chem_comp_descriptor']['SMILES_stereo'],'synonyms':[x['name'] for x in d.get('rcsb_chem_comp_synonyms',[]) if x.get('type')=='Synonym']}
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
mols={k:Chem.MolFromSmiles(v['SMILES_stereo']) for k,v in chem.items()}
fps={k:gen.GetFingerprint(v) for k,v in mols.items()}
chem['comparison']={'same_InChIKey':chem['72Q']['InChIKey']==chem['79A']['InChIKey'],'same_canonical_SMILES':Chem.MolToSmiles(mols['72Q'])==Chem.MolToSmiles(mols['79A']),'Morgan_r2_Tanimoto':DataStructs.TanimotoSimilarity(fps['72Q'],fps['79A'])}
summaries['ligands']=chem

(ROOT/'structural_summary.json').write_text(json.dumps(summaries,indent=2))
print(json.dumps(summaries,indent=2))
print('\nCONTACTS')
for c in all_contacts:
    print(c)
