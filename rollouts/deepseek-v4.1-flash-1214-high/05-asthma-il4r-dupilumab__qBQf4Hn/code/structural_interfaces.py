#!/usr/bin/env python3
import json, math
from pathlib import Path
import gemmi

DATA=Path('/app/analysis/data')
OUT=Path('/app/analysis/results')
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M'}

def residues(chain):
    return [r for r in chain if r.entity_type==gemmi.EntityType.Polymer and r.name in AA3]

def heavy_atoms(res):
    for a in res:
        if a.element.name not in ('H','D'):
            yield a

def contacts(st, chain_a, chain_b, cutoff=4.5):
    A=residues(st[0][chain_a]); B=residues(st[0][chain_b])
    c2=cutoff*cutoff
    pairs=set(); min_d=float('inf')
    for ra in A:
        for rb in B:
            hit=False
            for aa in heavy_atoms(ra):
                pa=aa.pos
                for bb in heavy_atoms(rb):
                    pb=bb.pos
                    dx=pa.x-pb.x; dy=pa.y-pb.y; dz=pa.z-pb.z; d2=dx*dx+dy*dy+dz*dz
                    if d2<min_d: min_d=d2
                    if d2<=c2:
                        hit=True
            if hit: pairs.add((ra.seqid.num,rb.seqid.num))
    residues_a=sorted({x for x,y in pairs}); residues_b=sorted({y for x,y in pairs})
    return {
      'chain_a':chain_a,'chain_b':chain_b,'cutoff_A':cutoff,
      'residue_pairs':len(pairs),'residues_a':len(residues_a),'residues_b':len(residues_b),
      'residues_a_numbers':residues_a,'residues_b_numbers':residues_b,
      'minimum_heavy_atom_distance_A':round(math.sqrt(min_d),3),
      'pairs':sorted(pairs)
    }

results={}
# 6WGL: C is human IL4R ECD; A/B are dupilumab heavy/light chains.
st=gemmi.read_structure(str(DATA/'6WGL.cif.gz'))
for cut in (4.5,5.0):
    results[f'dupilumab_IL4R_{cut}A']=contacts(st,'C','A',cut)
    results[f'dupilumab_light_IL4R_{cut}A']=contacts(st,'C','B',cut)
# IL4 and IL13 receptor complexes: B is IL4R, A ligand, C second receptor subunit.
st=gemmi.read_structure(str(DATA/'3BPL.cif.gz'))
for cut in (4.5,5.0): results[f'IL4_IL4R_3BPL_{cut}A']=contacts(st,'B','A',cut)
st=gemmi.read_structure(str(DATA/'3BPN.cif.gz'))
for cut in (4.5,5.0): results[f'IL4_IL4R_3BPN_{cut}A']=contacts(st,'B','A',cut)
st=gemmi.read_structure(str(DATA/'3BPO.cif.gz'))
for cut in (4.5,5.0): results[f'IL13_IL4R_3BPO_{cut}A']=contacts(st,'B','A',cut)

# IL4R-contact residue overlap on common UniProt numbering.
for cut in ('4.5','5.0'):
    ab=set(results[f'dupilumab_IL4R_{cut}A']['residues_a_numbers']) | set(results[f'dupilumab_light_IL4R_{cut}A']['residues_a_numbers'])
    il4=set(results[f'IL4_IL4R_3BPL_{cut}A']['residues_a_numbers'])
    il4rep=set(results[f'IL4_IL4R_3BPN_{cut}A']['residues_a_numbers'])
    il13=set(results[f'IL13_IL4R_3BPO_{cut}A']['residues_a_numbers'])
    overlap={
      'dupilumab_IL4R_contact_residues':sorted(ab),
      'dupilumab_and_IL4':sorted(ab & il4),
      'dupilumab_and_IL4_counts':[len(ab & il4),len(ab),len(il4)],
      'dupilumab_and_IL4_replicate_3BPN':sorted(ab & il4rep),
      'dupilumab_and_IL13':sorted(ab & il13),
      'dupilumab_and_IL13_counts':[len(ab & il13),len(ab),len(il13)],
      'union_ligand_contacts':sorted(il4|il13),
      'IL4_IL13_shared_contacts':sorted(il4 & il13),
      'IL4_IL13_shared_counts':[len(il4 & il13),len(il4),len(il13)],
      'dupilumab_overlap_with_union':sorted(ab & (il4|il13)),
      'union_counts':[len(ab & (il4|il13)),len(ab),len(il4|il13)]
    }
    # PDB construct residue 1 maps to UniProt P24394 residue 26 (+25 offset).
    for key,val in list(overlap.items()):
        if isinstance(val,list) and (not val or isinstance(val[0],int)) and not key.endswith('_counts'):
            overlap[key+'_uniprot']=[n+25 for n in val]
    results[f'overlap_{cut}A']=overlap

# Store compact result (omit full pair arrays except separate tsv can be regenerated).
compact={}
for k,v in results.items():
    if isinstance(v,dict): compact[k]={kk:vv for kk,vv in v.items() if kk!='pairs'}
(OUT/'structural_interfaces.json').write_text(json.dumps(compact,indent=2))
# TSV for traceability
lines=['comparison\tcutoff_A\tresidue_pairs\ta_residues\tb_residues\tminimum_distance_A']
for k,v in results.items():
    if 'residue_pairs' in v: lines.append(f"{k}\t{v['cutoff_A']}\t{v['residue_pairs']}\t{v['residues_a']}\t{v['residues_b']}\t{v['minimum_heavy_atom_distance_A']}")
(OUT/'structural_contact_counts.tsv').write_text('\n'.join(lines)+'\n')
print(json.dumps(compact,indent=2))
