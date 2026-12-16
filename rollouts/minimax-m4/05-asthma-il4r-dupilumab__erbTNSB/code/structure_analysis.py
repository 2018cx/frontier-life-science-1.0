#!/usr/bin/env python3
"""Residue-level analysis of dupilumab/IL-4Ra and cytokine/IL-4Ra structures.

Inputs are coordinate files from RCSB. Receptor residues are mapped to UniProt
P24394 by sequence alignment, so footprints can be compared across constructs.
"""
import copy, json, math, re, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import hypergeom
from Bio.PDB import PDBParser, Superimposer
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner

ROOT=Path('/app')
PDB=ROOT/'data/raw/pdb'
OUT=ROOT/'analysis/tables'
OUT.mkdir(parents=True,exist_ok=True)
uniprot=json.load(open(ROOT/'data/raw/uniprot_P24394.json'))
UP=uniprot['sequence']['value']
parser=PDBParser(QUIET=True)

AA3 = {
    'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE',
    'LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL',
}

def aa_residues(chain):
    return [r for r in chain if r.id[0]==' ' and r.resname in AA3]

def chain_seq(chain):
    return ''.join(seq1(r.resname) for r in aa_residues(chain))

def map_to_uniprot(chain):
    residues=aa_residues(chain); q=chain_seq(chain)
    al=PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1
    al.open_gap_score=-5; al.extend_gap_score=-0.5
    a=al.align(UP,q)[0]
    mapping={}
    for (us,ue),(qs,qe) in zip(a.aligned[0],a.aligned[1]):
        for k in range(ue-us):
            mapping[residues[qs+k]]=int(us+k+1)
    return mapping, a.score, q

def heavy_atoms(residues):
    out=[]
    for r in residues:
        for a in r.get_unpacked_list():
            if a.element!='H': out.append(a)
    return out

def coords(atoms):
    return np.array([a.coord for a in atoms],dtype=float)

def contact_residues(res_a,res_b,cutoff):
    aa=heavy_atoms(res_a); bb=heavy_atoms(res_b)
    if not aa or not bb: return {}
    tree=cKDTree(coords(aa)); d=tree.query(coords(bb),distance_upper_bound=cutoff)
    pairs=[]
    for j,(dist,idx) in enumerate(zip(*d)):
        if idx!=tree.n:
            pairs.append((aa[idx],bb[j],float(dist)))
    return pairs

def pair_table(pairs,map_a,map_b,label_a,label_b):
    rows=[]
    for a,b,d in pairs:
        ra=a.get_parent(); rb=b.get_parent()
        rows.append({'label_a':label_a,'label_b':label_b,'a_chain':ra.get_parent().id,'a_resid':ra.id[1],
                     'a_resname':ra.resname,'a_uniprot':map_a.get(ra), 'b_chain':rb.get_parent().id,
                     'b_resid':rb.id[1],'b_resname':rb.resname,'b_uniprot':map_b.get(rb),
                     'min_atom_distance_A':d})
    return rows

def subset(structure,chain_ids):
    s=copy.deepcopy(structure); m=s[0]
    for c in list(m):
        if c.id not in chain_ids: m.detach_child(c.id)
        else:
            for r in list(c):
                if r.id[0]!=' ': c.detach_child(r.id)
    return s

def sasa(structure,chain_ids):
    s=subset(structure,chain_ids)
    ShrakeRupley().compute(s,level='R')
    return s

def total_sasa(s):
    return float(sum(r.sasa for m in s for c in m for r in c))

def residue_sasa(s):
    return {(c.id,r.id):float(r.sasa) for m in s for c in m for r in c}

def metadata(pdb_id):
    txt=(PDB/f'{pdb_id}.pdb').read_text(errors='replace')
    res=re.search(r'^REMARK   2 RESOLUTION\.\s+([0-9.]+)',txt,re.M)
    rw=re.search(r'^REMARK   3   R VALUE            \(WORKING SET\) : ([0-9.]+)',txt,re.M)
    rf=re.search(r'^REMARK   3   FREE R VALUE\s+: ([0-9.]+)',txt,re.M)
    bio=re.search(r'^REMARK 350 AUTHOR DETERMINED BIOLOGICAL UNIT: (.+)$',txt,re.M)
    pisa=re.search(r'^REMARK 350 TOTAL BURIED SURFACE AREA: ([0-9.]+)',txt,re.M)
    return {'pdb_id':pdb_id,'resolution_A':float(res.group(1)) if res else None,
            'r_work':float(rw.group(1)) if rw else None,'r_free':float(rf.group(1)) if rf else None,
            'author_biological_unit':bio.group(1).strip() if bio else None,
            'pisa_total_buried_surface_A2':float(pisa.group(1)) if pisa else None}

# Structures and chain roles
specs={
 'dupilumab':('6WGL','C',['A','B']),
 'IL4_binary':('1IAR','B',['A']),
 'IL4_ternary':('3BPN','B',['A']),
 'IL13_ternary':('3BPO','B',['A']),
 'IL13_engineered_ternary':('5E4E','B',['A']),
 'nanobody_control':('8K4Q','A',['B']),
 'fab_control':('6OEL','B',['H','L']),
}
structures={}; maps={}; align_info=[]; all_pair_rows=[]; footprints={}; cutoff_rows=[]
for label,(pid,rchain,lchains) in specs.items():
    s=parser.get_structure(pid,PDB/f'{pid}.pdb'); structures[label]=s
    rc=s[0][rchain]; mp,score,q=map_to_uniprot(rc); maps[label]=mp
    align_info.append({'label':label,'pdb_id':pid,'receptor_chain':rchain,'ligand_chains':','.join(lchains),
                       'coordinate_receptor_residues':len(aa_residues(rc)),'mapped_uniprot_residues':len(mp),
                       'alignment_score':float(score),'receptor_sequence':q})
    ligres=[r for c in lchains for r in aa_residues(s[0][c])]
    for cutoff in [3.5,4.0,4.5,5.0]:
        pairs=contact_residues(ligres,aa_residues(rc),cutoff)
        fp={mp[b.get_parent()] for a,b,d in pairs if b.get_parent() in mp}
        cutoff_rows.append({'label':label,'pdb_id':pid,'cutoff_A':cutoff,'receptor_contact_residues':len(fp),
                            'receptor_contacts':','.join(map(str,sorted(fp)))})
        if cutoff==4.5:
            footprints[label]=fp
            print('contacts',label,'atom_pairs',len(pairs),'mapped_receptor_residues',len(fp),'mapping',len(mp),flush=True)
            # keep the closest atom distance per receptor residue
            best={}
            for a,b,d in pairs:
                r=b.get_parent()
                u=mp.get(r)
                if u is None: continue
                if u not in best or d<best[u][2]: best[u]=(r,a,d)
            for u,(r,a,d) in best.items():
                all_pair_rows.append({'label':label,'pdb_id':pid,'receptor_uniprot_pos':u,
                                      'receptor_pdb_resid':r.id[1],'receptor_resname':r.resname,
                                      'ligand_chain':a.get_parent().get_parent().id,
                                      'ligand_resid':a.get_parent().id[1],'ligand_resname':a.get_parent().resname,
                                      'min_atom_distance_A':d})

pd.DataFrame(align_info).to_csv(OUT/'structure_receptor_alignment.csv',index=False)
pd.DataFrame(cutoff_rows).to_csv(OUT/'structure_contact_cutoff_sensitivity.csv',index=False)
pd.DataFrame(all_pair_rows).sort_values(['label','receptor_uniprot_pos']).to_csv(OUT/'structure_residue_contacts_4p5A.csv',index=False)

# Interface SASA, protein atoms only
sasa_rows=[]
for label,(pid,rchain,lchains) in specs.items():
    s=structures[label]
    sr=sasa(s,[rchain]); sl=sasa(s,lchains); sc=sasa(s,[rchain]+lchains)
    a,b,c=total_sasa(sr),total_sasa(sl),total_sasa(sc)
    sasa_rows.append({'label':label,'pdb_id':pid,'receptor_SASA_A2':a,'ligand_SASA_A2':b,'complex_SASA_A2':c,
                      'buried_SASA_A2':a+b-c})
pd.DataFrame(sasa_rows).to_csv(OUT/'structure_interface_sasa.csv',index=False)

# Receptor superposition onto 6WGL and steric overlap with dupilumab
fixed=structures['dupilumab'][0]['C']; fmap=maps['dupilumab']
ab_atoms=heavy_atoms([r for cid in ['A','B'] for r in aa_residues(structures['dupilumab'][0][cid])])
ab_tree=cKDTree(coords(ab_atoms))
super_rows=[]; clash_rows=[]
for label in ['IL4_binary','IL4_ternary','IL13_ternary','IL13_engineered_ternary']:
    pid,rchain,lchains=specs[label]
    moving=copy.deepcopy(structures[label]); mm=maps[label]
    fixed_atoms=[]; moving_atoms=[]
    for r in aa_residues(fixed):
        u=fmap.get(r)
        if u is None or 'CA' not in r: continue
        rr=[x for x in aa_residues(moving[0][rchain]) if mm.get(x)==u and 'CA' in x]
        if rr: fixed_atoms.append(r['CA']); moving_atoms.append(rr[0]['CA'])
    sup=Superimposer(); sup.set_atoms(fixed_atoms,moving_atoms)
    all_atoms=[a for a in moving.get_atoms() if a.element!='H']
    sup.apply(all_atoms)
    cyt_atoms=heavy_atoms([r for cid in lchains for r in aa_residues(moving[0][cid])])
    d,idx=ab_tree.query(coords(cyt_atoms),distance_upper_bound=6.0)
    valid=[(float(x),int(i),a) for x,i,a in zip(d,idx,cyt_atoms) if i!=ab_tree.n]
    row={'label':label,'pdb_id':pid,'common_receptor_CA':len(fixed_atoms),'receptor_CA_RMSD_A':float(sup.rms)}
    for cut in [2.0,3.0,4.0]:
        sel=[x for x in valid if x[0]<cut]
        row[f'atom_pairs_lt_{cut:g}A']=len(sel)
        row[f'cytokine_residues_lt_{cut:g}A']=len({a.get_parent() for x,i,a in sel})
    row['min_antibody_cytokine_distance_A']=min(x[0] for x in valid) if valid else None
    super_rows.append(row)
    for x,i,a in valid:
        if x<4.0:
            clash_rows.append({'label':label,'pdb_id':pid,'distance_A':x,
                               'antibody_chain':ab_atoms[i].get_parent().get_parent().id,
                               'antibody_resid':ab_atoms[i].get_parent().id[1],
                               'cytokine_chain':a.get_parent().get_parent().id,
                               'cytokine_resid':a.get_parent().id[1]})
pd.DataFrame(super_rows).to_csv(OUT/'structure_superposition_competition.csv',index=False)
pd.DataFrame(clash_rows).to_csv(OUT/'structure_superposed_atom_clashes_lt4A.csv',index=False)

# Footprint comparisons
D=footprints['dupilumab']; I4a=footprints['IL4_binary']; I4=footprints['IL4_ternary']
I13=footprints['IL13_ternary']; I13b=footprints['IL13_engineered_ternary']
shared_primary=I4 & I13
shared_replicated=(I4a & I13b)
# Convert each structure-specific residue map to UniProt positions before
# intersecting; residue objects from different PDB files are not comparable.
common_pos=set.intersection(*[set(maps[x].values()) for x in
    ['dupilumab','IL4_binary','IL4_ternary','IL13_ternary','IL13_engineered_ternary']])
comp_rows=[]
def compare(name,epi,target):
    inter=epi & target
    universe=common_pos
    p=hypergeom.sf(len(inter)-1,len(universe),len(target),len(epi))
    comp_rows.append({'comparison':name,'epitope_residues':len(epi),'target_residues':len(target),
                      'overlap_residues':len(inter),'fraction_of_epitope':len(inter)/len(epi) if epi else None,
                      'fraction_of_target':len(inter)/len(target) if target else None,
                      'jaccard':len(inter)/len(epi|target) if epi|target else None,
                      'universe_common_receptor_residues':len(universe),'hypergeom_p':p,
                      'overlap_positions':','.join(map(str,sorted(inter)))})
compare('dupilumab_vs_IL4_binary',D,I4a)
compare('dupilumab_vs_IL4_ternary',D,I4)
compare('dupilumab_vs_IL13_ternary',D,I13)
compare('dupilumab_vs_IL13_engineered_ternary',D,I13b)
compare('dupilumab_vs_IL4_and_IL13_shared_primary',D,shared_primary)
compare('dupilumab_vs_IL4_and_IL13_shared_replicated',D,shared_replicated)
compare('dupilumab_vs_IL4_union_IL13_primary',D,I4|I13)
compare('nanobody_control_vs_IL4_and_IL13_shared_primary',footprints['nanobody_control'],shared_primary)
compare('fab_control_vs_IL4_and_IL13_shared_primary',footprints['fab_control'],shared_primary)
pd.DataFrame(comp_rows).to_csv(OUT/'structure_footprint_overlap.csv',index=False)

# Surface-patch control on the apo receptor chain from 6WGL
sasa_dup=sasa(structures['dupilumab'],['C']); rs=residue_sasa(sasa_dup)
surf=[]; centers=[]
for r in aa_residues(fixed):
    u=fmap.get(r)
    if u is not None and rs[(fixed.id,r.id)]>=20.0 and 'CA' in r:
        surf.append(u); centers.append(r['CA'].coord)
surf=np.array(surf); centers=np.array(centers); k=len(D)
rng=np.random.default_rng(20261215)
# Every possible contiguous patch: a surface residue plus its k nearest surface residues.
patch_overlap_shared=[]; patch_overlap_union=[]; patch_overlap_i4=[]; patch_overlap_i13=[]
for i in range(len(surf)):
    order=np.argsort(np.linalg.norm(centers-centers[i],axis=1))[:k]
    p=set(surf[order])
    patch_overlap_shared.append(len(p&shared_primary)); patch_overlap_union.append(len(p&(I4|I13)))
    patch_overlap_i4.append(len(p&I4)); patch_overlap_i13.append(len(p&I13))
# Uniform random surface sets
rand_shared=[]; rand_union=[]; rand_i4=[]; rand_i13=[]
for _ in range(100000):
    p=set(rng.choice(surf,size=k,replace=False))
    rand_shared.append(len(p&shared_primary)); rand_union.append(len(p&(I4|I13)))
    rand_i4.append(len(p&I4)); rand_i13.append(len(p&I13))
def emp(obs,x): return (1+sum(v>=obs for v in x))/(len(x)+1)
control=[]
for name,target,obs,spatial,uniform in [
 ('IL4_and_IL13_shared',shared_primary,len(D&shared_primary),patch_overlap_shared,rand_shared),
 ('IL4_union_IL13',I4|I13,len(D&(I4|I13)),patch_overlap_union,rand_union),
 ('IL4',I4,len(D&I4),patch_overlap_i4,rand_i4),('IL13',I13,len(D&I13),patch_overlap_i13,rand_i13)]:
    control.append({'target':name,'observed_overlap':obs,'dupilumab_epitope_size':k,
                    'surface_residues':len(surf),'spatial_patch_mean':float(np.mean(spatial)),
                    'spatial_patch_max':int(np.max(spatial)),'spatial_patch_empirical_p':emp(obs,spatial),
                    'uniform_set_mean':float(np.mean(uniform)),'uniform_set_max':int(np.max(uniform)),
                    'uniform_set_empirical_p':emp(obs,uniform)})
pd.DataFrame(control).to_csv(OUT/'structure_surface_patch_controls.csv',index=False)

# Compact machine-readable summary
summary={
 'metadata':[metadata(pid) for pid in ['6WGL','1IAR','3BPN','3BPO','5E4E','8K4Q','6OEL']],
 'footprints_uniprot_4p5A':{k:sorted(v) for k,v in footprints.items()},
 'shared_IL4_IL13_primary':sorted(shared_primary),
 'shared_IL4_IL13_replicated':sorted(shared_replicated),
 'surface_control':control,
}
json.dump(summary,open(OUT/'structure_summary.json','w'),indent=2)
print(json.dumps(summary,indent=2))
