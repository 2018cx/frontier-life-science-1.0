import gemmi, json
def ligand_pos(st, ligname):
    pts=[]
    for ch in st[0]:
        for r in ch:
            if r.name==ligname:
                for a in r:
                    if a.element.name!="H": pts.append((ch.name,r.seqid.num,a.name,a.pos))
    return pts
def pocket(st, lpts, cutoff):
    ns=gemmi.NeighborSearch(st[0], st.cell, cutoff); ns.populate(include_h=False)
    res={}
    for chn,seq,an,pos in lpts:
        for mark in ns.find_atoms(pos, radius=cutoff):
            cra=mark.to_cra(st[0]); chain, residue, atom = cra.chain, cra.residue, cra.atom
            if gemmi.find_tabulated_residue(residue.name).kind!=gemmi.ResidueKind.AA: continue
            key=(chain.name, residue.seqid.num, residue.name)
            d=pos.dist(atom.pos)
            if key not in res or d<res[key]: res[key]=d
    return res
st9=gemmi.read_structure("data/9R90.cif"); st7=gemmi.read_structure("data/7RMP.cif")
st6=gemmi.read_structure("data/6HXM.cif"); stT=gemmi.read_structure("data/9T5S.cif")
w1k=ligand_pos(st9,"W1K"); q5b=ligand_pos(st7,"Q5B"); coa6=ligand_pos(st6,"COA"); a1j=ligand_pos(stT,"A1JTY")
print("heavy atoms W1K:",len(w1k),"Q5B:",len(q5b),"COA:",len(coa6),"A1JTY:",len(a1j))
pk_w=pocket(st9,w1k,5.0); pk_q=pocket(st7,q5b,5.0); pk_a=pocket(stT,a1j,5.0)
w={(s,n):d for (ch,s,n),d in pk_w.items()}; q={(s,n):d for (ch,s,n),d in pk_q.items()}
print("\nW1K pocket (9R90) n=%d residues <=5A:"%len(w))
for (s,n),d in sorted(w.items()): print(f"  {n}{s} {d:.2f}")
shared=set(w)&set(q)
print("\nQ5B citryl-CoA pocket (7RMP) n=%d; shared with W1K: %d  Jaccard=%.3f"%(len(q),len(shared),len(shared)/len(set(w)|set(q))))
print("shared residues:",sorted(f"{n}{s}" for s,n in shared))
print("\nW1K tight contacts <=3.6A:")
for (s,n),d in sorted(w.items(),key=lambda x:x[1]):
    if d<=3.6: print(f"  {n}{s} {d:.2f}")
print("\n9T5S bempedoic acid (A1JTY) in PPARalpha pocket n=%d:"%len(pk_a))
for (ch,s,n),d in sorted(pk_a.items(),key=lambda x:x[1])[:14]: print(f"  {n}{s} {d:.2f}")
json.dump({"W1K_pocket":{f"{n}{s}":round(d,2) for (s,n),d in w.items()},
           "Q5B_pocket_size":len(q),
           "shared":sorted(f"{n}{s}" for s,n in shared),
           "jaccard":len(shared)/len(set(w)|set(q)),
           "PPARa_A1JTY_pocket":{f"{n}{s}":round(d,2) for (ch,s,n),d in pk_a.items()}},
          open("outputs/pocket_analysis.json","w"), indent=1)
