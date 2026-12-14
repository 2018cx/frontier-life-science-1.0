import gemmi, json
from Bio import Align
def chain_seq_residues(st):
    best=None
    for ch in st[0]:
        rr=[r for r in ch if gemmi.find_tabulated_residue(r.name).is_amino_acid()]
        if best is None or len(rr)>len(best[1]): best=(ch,rr)
    ch,rr=best
    return ch,rr,"".join(gemmi.find_tabulated_residue(r.name).one_letter_code for r in rr)
def superpose(tf_cif, ref_cif):
    t=gemmi.read_structure(tf_cif); r=gemmi.read_structure(ref_cif)
    tc,tr,ts=chain_seq_residues(t); rc,rr,rs=chain_seq_residues(r)
    al=Align.PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1
    al.open_gap_score=-8; al.extend_gap_score=-1
    a=al.align(ts,rs)[0]; pmap={}; tca=[]; rca=[]
    for (q0,q1),(t0,t1) in zip(*a.aligned):
        for q,t in zip(range(q0,q1),range(t0,t1)):
            a1=tr[q].find_atom('CA',' '); a2=rr[t].find_atom('CA',' ')
            if a1 and a2: tca.append(a1.pos); rca.append(a2.pos); pmap[q]=t
    sup=gemmi.superpose_positions(tca,rca)
    return t, tc, tr, r, rc, rr, pmap, sup
def lig_atoms(chain, cid):
    out=[]
    for res in chain:
        if res.name==cid:
            for at in res:
                if at.element!=gemmi.Element('H'): out.append((at.name,at.pos))
    return out
def clash_count(st, chain, residues, tf, lig):
    nclash=0; n4=0; closest=9
    for r in residues:
        for at in r:
            if at.element==gemmi.Element('H'): continue
            p=tf.apply(at.pos)
            for _,lp in lig:
                d=(p-lp).length()
                closest=min(closest,d)
                if d<2.0: nclash+=1
                if d<=4.0: n4+=1
    return nclash,n4,round(closest,2)
# reference ligand poses
refs={'6NZP/LB7':('pdb/6NZP.cif','LB7'),'6NZQ/LB4':('pdb/6NZQ.cif','LB4'),'6NZR/LAJ':('pdb/6NZR.cif','LAJ')}
paralogs={'JAK1':'pdb/4L00.cif','JAK2':'pdb/4FVP.cif'}
results={}
for tag,(rcif,cid) in refs.items():
    t,tc,tr,r,rc,rr,pmap,sup = superpose(paralogs['JAK1'], rcif) if False else (None,None,None,None,None,None,None,None)
    row={}
    for pname,pcif in paralogs.items():
        t,tc,tr,r,rc,rr,pmap,sup = superpose(pcif, rcif)
        tf=sup.transform.inverse()
        lig=lig_atoms(rc, cid)
        nc,n4,cl=clash_count(t,tc,tr,tf,lig)
        row[pname]={'rmsd':round(sup.rmsd,2),'clashes_lt2A':nc,'atoms_le4A':n4,'closest_A':cl}
    # self check: reference onto itself
    t,tc,tr,r,rc,rr,pmap,sup = superpose(rcif, rcif)
    tf=sup.transform.inverse(); lig=lig_atoms(rc,cid)
    nc,n4,cl=clash_count(t,tc,tr,tf,lig)
    row['TYK2_self']={'rmsd':round(sup.rmsd,3),'clashes_lt2A':nc,'atoms_le4A':n4,'closest_A':cl}
    results[tag]=row
print(json.dumps(results, indent=1))
json.dump(results, open('/app/analysis/results/pocket_robustness.json','w'), indent=1)
