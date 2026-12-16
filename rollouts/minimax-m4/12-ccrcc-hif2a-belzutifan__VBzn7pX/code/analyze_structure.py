#!/usr/bin/env python3
"""Analyze ligand contacts and species/construct identity for PDB 7W80."""
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio import Align
from pathlib import Path
import csv, json, math
import numpy as np

root=Path('/app/analysis')
cif=root/'rcsb/7W80.cif'
out=root/'structure'; out.mkdir(exist_ok=True)
parser=MMCIFParser(QUIET=True)
s=parser.get_structure('7W80',str(cif))
model=s[0]
D=MMCIF2Dict(str(cif))

# All non-hydrogen ligand atoms.
lig_res=None
for chain in model:
    for res in chain:
        if res.id[0]=='H_72Q' or res.resname=='72Q':
            lig_res=res
            lig_chain=chain.id
assert lig_res is not None
lig_atoms=[a for a in lig_res if a.element!='H']

# Protein atoms (exclude water and ligand); record closest contact by residue.
pairs=[]
for chain in model:
    for res in chain:
        if res.id[0]!=' ':
            continue
        for atom in res:
            if atom.element=='H':
                continue
            for la in lig_atoms:
                dist=atom-la
                pairs.append((dist,chain.id,res.id[1],res.resname,atom.get_name(),la.get_name(),atom.coord.tolist(),la.coord.tolist()))
pairs.sort(key=lambda x:x[0])
with open(out/'7W80_all_atom_pairs.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['distance_A','protein_auth_asym','protein_auth_seq_id','protein_resname','protein_atom','ligand_atom','protein_xyz','ligand_xyz']); w.writerows(pairs)

for cutoff in (3.0,3.5,4.0,4.5):
    residues={}
    for p in pairs:
        if p[0] <= cutoff:
            key=(p[1],p[2],p[3])
            if key not in residues or p[0] < residues[key][0]:
                residues[key]=p
    print(f'CONTACT_RESIDUES cutoff={cutoff:.1f} A n={len(residues)}')
    for key,p in sorted(residues.items(), key=lambda kv:int(kv[0][1])):
        print(f'  chain={key[0]} seq={key[1]} res={key[2]} min={p[0]:.3f} A protein_atom={p[4]} ligand_atom={p[5]}')
    print()

print('CLOSEST_ATOM_PAIRS cutoff=4.0 A')
for p in pairs:
    if p[0] <= 4.0:
        print(f'  {p[0]:.3f} A chain={p[1]} {p[3]}{p[2]}.{p[4]} -- 72Q.{p[5]}')
print()

# Map polymer construct positions to source UniProt positions using SIFTS scheme.
scheme=[]
for i in range(len(D['_pdbx_poly_seq_scheme.asym_id'])):
    scheme.append({k:D['_pdbx_poly_seq_scheme.'+k][i] for k in ['asym_id','entity_id','seq_id','mon_id','pdb_seq_num','auth_seq_num','pdb_mon_id','auth_mon_id']})
for asym in ('A','B'):
    rows=[r for r in scheme if r['asym_id']==asym]
    modeled=[r for r in rows if r['pdb_mon_id']!='?']
    print(f'POLYMER chain={asym} construct_len={len(rows)} modeled={len(modeled)} first_modeled={modeled[0]} last_modeled={modeled[-1]}')

# Identify contacts by chain and summarize ligand B factors/occupancy.
contact_res=[]
for p in pairs:
    if p[0] <= 4.0:
        contact_res.append((p[1],int(p[2]),p[3]))
contact_res=sorted(set(contact_res),key=lambda x:(x[0],x[1]))
print('UNIQUE_4A_RESIDUES',contact_res)
# Nearest ligand approach to each polymer chain establishes which chain forms the pocket.
for chain in model:
    ds=[]
    for res in chain:
        if res.id[0]!=' ':
            continue
        for atom in res:
            if atom.element=='H':
                continue
            for la in lig_atoms:
                ds.append(atom-la)
    if ds:
        print(f'CHAIN_MIN_LIGAND_DISTANCE chain={chain.id} min={min(ds):.3f} A')
print('LIGAND_ATOMS',len(lig_atoms),'occupancies',sorted(set(a.get_occupancy() for a in lig_atoms)),
      'B_mean',np.mean([a.get_bfactor() for a in lig_atoms]),'B_min',min(a.get_bfactor() for a in lig_atoms),'B_max',max(a.get_bfactor() for a in lig_atoms))

# Pairwise sequence identity for full human/mouse proteins and relevant construct.
def read_fasta(p):
    lines=Path(p).read_text().splitlines(); return ''.join(x.strip() for x in lines if not x.startswith('>'))
human=read_fasta(root/'uniprot/Q99814.fasta'); mouse=read_fasta(root/'uniprot/P97481.fasta')
aligner=Align.PairwiseAligner(); aligner.mode='global'; aligner.match_score=1; aligner.mismatch_score=0; aligner.open_gap_score=-1; aligner.extend_gap_score=-0.5
aln=aligner.align(human,mouse)[0]
# Calculate identities from aligned blocks.
a_h,a_m=aln[0],aln[1]
aligned=sum(x!='-' and y!='-' for x,y in zip(a_h,a_m)); identical=sum(x==y and x!='-' for x,y in zip(a_h,a_m))
print(f'FULL_EPAS1 human_len={len(human)} mouse_len={len(mouse)} aligned={aligned} identical={identical} identity_over_aligned={identical/aligned:.4f} identity_over_human={identical/len(human):.4f}')
# Mouse construct has an added initiator M at entity position 1; SIFTS maps entity
# position 2 to mouse residue 3, so entity positions 2-360 are mouse 3-361.
ent2=json.load(open(root/'rcsb/7W80_entity2.json'))['entity_poly']['pdbx_seq_one_letter_code_can']
mouse_construct=mouse[2:361]
print('ENTITY2_AFTER_INITIATOR_VS_MOUSE_3_361',len(ent2),len(mouse_construct),ent2[1:]==mouse_construct)
human_construct=human[2:361]
ident=sum(a==b for a,b in zip(human_construct,mouse_construct))
print(f'CONSTRUCT human_3_361_vs_mouse_3_361 len={len(human_construct)} identical={ident} identity={ident/len(human_construct):.4f}')
# Human and mouse numbering is gap-free and identical through residue 361, so
# source-numbered PDB contacts can be compared directly with UniProt positions.
for asym,seqid,resname in contact_res:
    if asym=='B':
        hres=human[int(seqid)-1]
        mres=mouse[int(seqid)-1]
        print(f'CONTACT_MAP source_residue={seqid} mouse={mres}{seqid} human={hres}{seqid} same={hres==mres}')
