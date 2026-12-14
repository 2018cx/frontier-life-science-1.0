#!/usr/bin/env python3
"""
Structural basis for deucravacitinib selectivity for TYK2 JH2 over JAK1/2/3 JH2.
- Sequence: UniProt JH2 domains, pairwise global alignment to TYK2.
- Structure: superpose apo JAK1 JH2 (4L00) and JAK2 JH2 (4FVP) onto ligand-bound
  TYK2 JH2 (6NZP, LB7 = non-deuterated deucravacitinib), map LB7 contact residues,
  count steric clashes of the LB7 pose inside each paralog pocket.
JAK3 has no JH2 PDB structure -> sequence comparison only.
"""
import json, gemmi, numpy as np
from Bio import Align

def fasta_seq(path):
    return "".join(open(path).read().split("\n")[1:])

UNIPROT={"TYK2":("P29597",589,875),"JAK1":("P23458",583,855),
         "JAK2":("O60674",545,809),"JAK3":("P52333",521,781)}
jh2={}
for name,(acc,s,e) in UNIPROT.items():
    full=fasta_seq(f"/app/analysis/struct/{name}.fasta")
    jh2[name]=full[s-1:e]
    print(name,"JH2 residues",s,"-",e,"len",len(jh2[name]))

def align_map(query, target):
    """map query index -> target index via global alignment (Needleman-Wunsch)"""
    al=Align.PairwiseAligner(); al.mode="global"
    al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-8; al.extend_gap_score=-1
    a=al.align(query,target)[0]
    qs,ts=a.aligned
    m={}
    for (q0,q1),(t0,t1) in zip(qs,ts):
        for q,t in zip(range(q0,q1),range(t0,t1)): m[q]=t
    return m, a

ty=jh2["TYK2"]
# TYK2 UniProt numbering of JH2 starts at 589 -> index offset
OFF=589-1
# LB7 contact residues (from contacts.py, <=4.0 A, unique, protein only)
pocket=[595,596,597,598,603,640,642,671,687,688,689,690,691,692,693,694,
        734,736,738,739,741,744,745,758,759]
pocket=[p for p in pocket if p-OFF < len(ty)]
print("\n=== Sequence identity: whole JH2 and LB7 contact positions ===")
seq_summary={}
for name in ["JAK1","JAK2","JAK3"]:
    m,a=align_map(ty, jh2[name])
    # whole-domain identity (aligned, non-gap pairs)
    pairs=[(q,t) for q,t in m.items()]
    ident=sum(ty[q]==jh2[name][t] for q,t in pairs)/len(pairs)
    # pocket identity
    pres=[(p, ty[p-OFF], m.get(p-OFF)) for p in pocket]
    pres=[(p,qres,tidx) for (p,qres,tidx) in pres if tidx is not None]
    pid=sum(qres==jh2[name][t] for _,qres,t in pres)/len(pres)
    mapping=[]
    for p,qres,t in pres:
        tres=jh2[name][t]
        mapping.append((p,qres,UNIPROT[name][1]+t,tres, qres==tres))
    seq_summary[name]={"whole_JH2_identity":round(ident,4),
                       "pocket_identity":round(pid,4),"mapping":mapping}
    print(f"\n{name}: whole JH2 identity {ident:.3f} | LB7-pocket identity {pid:.3f}")
    diffs=[x for x in mapping if not x[4]]
    print("  pocket differences (TYK2 pos: TYK2 aa -> %s aa at %s pos):"%(name,name))
    for p,q,tp,r,same in diffs: print(f"    TYK2 {q}{p}  ->  {name} {r}{tp}")
json.dump({k:{kk:vv for kk,vv in v.items() if kk!='mapping'} | {"mapping":v["mapping"]} for k,v in seq_summary.items()},
          open("/app/analysis/results/jak_sequence_selectivity.json","w"), indent=1)

# ---------------- structural superposition ----------------
def chain_seq_residues(st):
    model=st[0]
    # pick longest polymer chain
    best=None
    for ch in model:
        rr=[r for r in ch if gemmi.find_tabulated_residue(r.name).is_amino_acid()]
        if best is None or len(rr)>len(best[1]): best=(ch,rr)
    ch,rr=best
    seq="".join(gemmi.find_tabulated_residue(r.name).one_letter_code for r in rr)
    return ch, rr, seq

ty_st=gemmi.read_structure("/app/analysis/struct/pdb/6NZP.cif")
ty_ch, ty_res, ty_s = chain_seq_residues(ty_st)
print("\n6NZP chain",ty_ch.name,"residues",len(ty_res),
      "VAL690 check:", (next(r.name for r in ty_res if r.seqid.num==690) if 690 in [r.seqid.num for r in ty_res] else "n/a"))

def superpose_and_clash(paralog, cif, out_json):
    p_st=gemmi.read_structure(cif)
    p_ch, p_res, p_s = chain_seq_residues(p_st)
    # align structure chain sequences directly
    al=Align.PairwiseAligner(); al.mode="global"
    al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-8; al.extend_gap_score=-1
    a=al.align(ty_s, p_s)[0]
    tqs,tts=a.aligned
    pairs=[]
    for (q0,q1),(t0,t1) in zip(tqs,tts):
        for q,t in zip(range(q0,q1),range(t0,t1)): pairs.append((q,t))
    ty_ca=[]; p_ca=[]
    pmap={}
    for q,t in pairs:
        ra, rb = ty_res[q], p_res[t]
        ca_a, ca_b = ra.find_atom("CA"," "), rb.find_atom("CA"," ")
        if ca_a and ca_b:
            ty_ca.append(ca_a.pos); p_ca.append(ca_b.pos)
            pmap[q]=t
    sup=gemmi.superpose_positions(p_ca, ty_ca)   # transform paralog -> TYK2 frame
    tf=sup.transform.inverse()
    print(f"\n{paralog} {cif}: aligned Cα pairs={len(ty_ca)} RMSD={sup.rmsd:.2f} A")
    # LB7 heavy atoms in TYK2 frame
    lig=[]
    for r in ty_res: pass
    for r in ty_ch:
        if r.name=="LB7":
            for at in r:
                if at.element!=gemmi.Element("H"): lig.append((at.name, at.pos))
    # transform paralog protein atoms, count clashes (<2.0A) and contacts (<4.0A) to LB7
    clashes=0; contacts=[]
    for r in p_res:
        for at in r:
            if at.element==gemmi.Element("H"): continue
            pos=tf.apply(at.pos)
            for ln,lp in lig:
                d=(pos-lp).length()
                if d<2.0: clashes+=1
                if d<=4.0: contacts.append((r.name,r.seqid.num,ln,round(d,2)))
    # mapped pocket identities in structure
    pm=[]
    for p in pocket:
        # TYK2 structure index: find residue with seqid p in ty_res
        qidx=next((i for i,r in enumerate(ty_res) if r.seqid.num==p), None)
        if qidx is None or qidx not in pmap: continue
        rr=p_res[pmap[qidx]]
        pm.append((p, ty_res[qidx].name, rr.seqid.num, rr.name))
    n_diff=sum(1 for _,a,_,b in pm if a!=b)
    res={"paralog":paralog,"ca_rmsd":round(sup.rmsd,3),"aligned_pairs":len(ty_ca),
         "LB7_clashes_lt2A":clashes,"LB7_contacts_le4A":len(contacts),
         "pocket_residue_differences":n_diff,"pocket_total":len(pm),
         "pocket_map":pm,"closest_contacts":sorted(set(contacts),key=lambda x:x[3])[:12]}
    json.dump(res, open(out_json,"w"), indent=1, default=str)
    print("  LB7-pose clashes (<2.0A):",clashes,"| atoms within 4A:",len(contacts),
          "| pocket residue differences:",n_diff,"/",len(pm))
    print("  closest:", sorted(set(contacts),key=lambda x:x[3])[:8])
    return res

r1=superpose_and_clash("JAK1","/app/analysis/struct/pdb/4L00.cif",
                       "/app/analysis/results/JAK1_pocket_superpose.json")
r2=superpose_and_clash("JAK2","/app/analysis/struct/pdb/4FVP.cif",
                       "/app/analysis/results/JAK2_pocket_superpose.json")
print("\nsaved JSON results")
