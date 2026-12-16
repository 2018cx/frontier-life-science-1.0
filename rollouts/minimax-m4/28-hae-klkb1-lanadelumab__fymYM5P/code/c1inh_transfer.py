#!/usr/bin/env python3
"""Pose-transfer prediction: C1-INH reactive loop from C1s complex onto KLKB1."""
import json, numpy as np, pandas as pd
from Bio.PDB import MMCIFParser, PDBParser, Superimposer
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
ROOT='/app/analysis'; cif=MMCIFParser(QUIET=True); pdb=PDBParser(QUIET=True)
kl=json.load(open(f'{ROOT}/uniprot_P03952.json'))['sequence']['value']

def std(ch): return [r for r in ch if r.id[0]==' ']
def atoms(ch): return [(r,a) for r in std(ch) for a in r.get_atoms() if (a.element or a.get_name()[0]).upper()!='H']
def map_chain_to_klkb1(chain,start=391,end=638):
    rs=std(chain);seq=''.join(seq1(r.resname) for r in rs);target=kl[start-1:end]
    al=PairwiseAligner();al.mode='global';al.match_score=3;al.mismatch_score=-1;al.open_gap_score=-8;al.extend_gap_score=-1
    a=al.align(target,seq)[0];mp={}
    for (ts,te),(qs,qe) in zip(*a.aligned):
        for k in range(te-ts):mp[rs[qs+k].id]=start+ts+k
    return mp,a
def cdist(a,b): return np.sqrt(((a[:,None,:]-b[None,:,:])**2).sum(axis=2))
def main():
    ref=pdb.get_structure('4OGY',f'{ROOT}/4OGY.pdb')[0]
    mov=cif.get_structure('8W18',f'{ROOT}/8W18.cif')[0]
    mp,aln=map_chain_to_klkb1(mov['B'])
    # Use only the C1s catalytic-core neighbourhood (C-alpha within 6 A of its
    # catalytic triad) because a whole-domain fit is dominated by divergent loops.
    cat=[a.coord for p in [475,529,632] for r in std(mov['B']) if r.id[1]==p for a in r.get_atoms()]
    ref_at=[];mov_at=[];keys=[]
    for r in std(mov['B']):
        if 'CA' not in r or mp.get(r.id) is None:continue
        if min(float(np.linalg.norm(r['CA'].coord-c)) for c in cat)>6.0:continue
        ms=[x for x in std(ref['A']) if x.id[1]==mp[r.id] and 'CA' in x]
        if ms:ref_at.append(ms[0]['CA']);mov_at.append(r['CA']);keys.append(mp[r.id])
    sup=Superimposer();sup.set_atoms(ref_at,mov_at);sup.apply(mov)
    kl_atoms=atoms(ref['A']);kl_xyz=np.array([a.coord for _,a in kl_atoms])
    inh_atoms=atoms(mov['I']);inh_xyz=np.array([a.coord for _,a in inh_atoms])
    d=cdist(inh_xyz,kl_xyz)
    rows=[]
    for r in std(mov['I']):
        if 455<=r.id[1]<=475:
            idx=[i for i,(rr,a) in enumerate(inh_atoms) if rr.id==r.id];x=inh_xyz[idx]
            dd=cdist(x,kl_xyz);j=np.unravel_index(dd.argmin(),dd.shape)
            rows.append(dict(c1inh_res=f'{seq1(r.resname)}{r.id[1]}',min_distance_to_KLKB1=float(dd.min()),closest_KLKB1_atom=f'{seq1(kl_atoms[j[1]][0].resname)}{kl_atoms[j[1]][0].id[1]}:{kl_atoms[j[1]][1].get_name()}',atoms_within_4p5=int((dd<4.5).sum())))
    out=pd.DataFrame(rows);out.to_csv(f'{ROOT}/tables/c1inh_rcl_transfer_contacts.tsv',sep='\t',index=False)
    # key distances
    def atom(chain,seq,atom):
        for r in std(chain):
            if r.id[1]==seq and atom in r:return r[atom]
        return None
    key=[]
    for label,a,b in [
      ('C1INH_R466_to_KLKB1_D572_OD1',atom(mov['I'],466,'NH1'),atom(ref['A'],572,'OD1')),
      ('C1INH_R466_to_KLKB1_D572_OD2',atom(mov['I'],466,'NH2'),atom(ref['A'],572,'OD2')),
      ('C1INH_R466_to_KLKB1_S578_OG',atom(mov['I'],466,'C'),atom(ref['A'],578,'OG')),
      ('C1INH_T467_to_KLKB1_S578_OG',atom(mov['I'],467,'OG1'),atom(ref['A'],578,'OG')),
    ]:
        key.append(dict(comparison=label,distance=float(np.linalg.norm(a.coord-b.coord)) if a is not None and b is not None else np.nan))
    pd.DataFrame(key).to_csv(f'{ROOT}/tables/c1inh_rcl_transfer_key_distances.tsv',sep='\t',index=False)
    # overlap with lanadelumab
    ab_atoms=atoms(ref['H'])+atoms(ref['L']);ab_xyz=np.array([a.coord for _,a in ab_atoms]);da=cdist(inh_xyz,ab_xyz)
    ov=dict(c1s_to_KLKB1_ca_rmsd=float(sup.rms),aligned_ca=len(keys),c1inh_atoms=len(inh_atoms),c1inh_atoms_within_4p5_KLKB1=int((d.min(axis=1)<4.5).sum()),c1inh_atom_pairs_lt_2A_with_lanadelumab=int((da<2).sum()),c1inh_atom_pairs_lt_3A_with_lanadelumab=int((da<3).sum()),c1inh_atoms_within_4p5_lanadelumab=int((da.min(axis=1)<4.5).sum()))
    pd.DataFrame([ov]).to_csv(f'{ROOT}/tables/c1inh_rcl_transfer_summary.tsv',sep='\t',index=False)
    print(pd.DataFrame([ov]).to_string(index=False));print('\n',out.to_string(index=False));print('\n',pd.DataFrame(key).to_string(index=False))
if __name__=='__main__':main()
