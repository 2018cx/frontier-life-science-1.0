import gemmi, json
from Bio import Align
# 4OLI = TYK2 JH2-JH1 tandem with ligand 2TT (orthosteric JH1 ATP-site inhibitor)
tandem=gemmi.read_structure("/app/analysis/struct/pdb/4OLI.cif")
nzp=gemmi.read_structure("/app/analysis/struct/pdb/6NZP.cif")
def longest(st):
    best=None
    for ch in st[0]:
        rr=[r for r in ch if gemmi.find_tabulated_residue(r.name).is_amino_acid()]
        if best is None or len(rr)>len(best[1]): best=(ch,rr)
    return best
tch,trr=longest(tandem); nch,nrr=longest(nzp)
print("4OLI chain",tch.name,"residues",trr[0].seqid.num,"-",trr[-1].seqid.num, "n=",len(trr))
# find 2TT location and contacts
lig=None
for r in tch:
    if r.name=="2TT": lig=r
print("2TT seqid", lig.seqid)
contacts=[]
for r in trr:
    for a in r:
        if a.element==gemmi.Element("H"): continue
        for la in lig:
            if la.element==gemmi.Element("H"): continue
            if (a.pos-la.pos).length()<=4.0:
                contacts.append((r.name,r.seqid.num, round((a.pos-la.pos).length(),2))); break
resnums=sorted(set(n for _,n,_ in contacts))
print("2TT contact residues (UniProt numbering):", resnums)
print("-> all in JH1 (897-1176)?", all(897<=n<=1176 for n in resnums),
      "| any in JH2 (589-875)?", any(589<=n<=875 for n in resnums))
# LB7 contacts in 6NZP
lb7_contacts=set()
for r in nch:
    if not gemmi.find_tabulated_residue(r.name).is_amino_acid(): continue
    for a in r:
        if a.element==gemmi.Element("H"): continue
        for r2 in nch:
            if r2.name!="LB7": continue
            for la in r2:
                if la.element!=gemmi.Element("H") and (a.pos-la.pos).length()<=4.0:
                    lb7_contacts.add(r.seqid.num)
print("LB7 contact residues:", sorted(lb7_contacts))
print("-> all in JH2 (589-875)?", all(589<=n<=875 for n in lb7_contacts))
# superpose tandem JH2 region onto 6NZP, then measure LB7 vs 2TT centroid distance
tseq="".join(gemmi.find_tabulated_residue(r.name).one_letter_code for r in trr)
nseq="".join(gemmi.find_tabulated_residue(r.name).one_letter_code for r in nrr)
al=Align.PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1
al.open_gap_score=-8; al.extend_gap_score=-1
a=al.align(nseq,tseq)[0]
tp=[]; np_=[]
for (q0,q1),(t0,t1) in zip(*a.aligned):
    for q,t in zip(range(q0,q1),range(t0,t1)):
        ca1=nrr[q].find_atom("CA"," "); ca2=trr[t].find_atom("CA"," ")
        if ca1 and ca2: np_.append(ca1.pos); tp.append(ca2.pos)
sup=gemmi.superpose_positions(tp, np_)  # transform tandem -> 6NZP frame: use inverse
tf=sup.transform.inverse()
def centroid(res):
    ps=[a.pos for a in res if a.element!=gemmi.Element("H")]
    return gemmi.Position(sum(p.x for p in ps)/len(ps), sum(p.y for p in ps)/len(ps), sum(p.z for p in ps)/len(ps))
lb_c=centroid(next(r for r in nch if r.name=="LB7"))
tt_c_tf=tf.apply(centroid(lig)); tt_c_tf=gemmi.Position(tt_c_tf.x,tt_c_tf.y,tt_c_tf.z)
dist=(lb_c-tt_c_tf).length()
out={"site_2TT_residues":resnums,"site_2TT_all_in_JH1":all(897<=n<=1176 for n in resnums),
     "site_LB7_residues":sorted(lb7_contacts),"site_LB7_all_in_JH2":all(589<=n<=875 for n in lb7_contacts),
     "centroid_distance_LB7_vs_2TT_A":round(dist,2),"superposition_RMSD_A":round(sup.rmsd,2)}
json.dump(out, open("/app/analysis/results/jh1_vs_jh2_sites.json","w"), indent=1)
print(json.dumps(out, indent=1))
