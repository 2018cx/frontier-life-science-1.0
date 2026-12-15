import json, warnings
warnings.filterwarnings("ignore")
import numpy as np
from Bio.PDB import MMCIFParser, PPBuilder, Selection
from Bio.PDB.SASA import ShrakeRupley
from scipy.spatial import cKDTree

parser=MMCIFParser(QUIET=True)
def load(path):
    s=parser.get_structure(path,path)
    return s

def chain_seq(chain):
    pp=PPBuilder()
    peptides=pp.build_peptides(chain)
    return "".join(str(p.get_sequence()) for p in peptides)

def heavy_atoms(chain):
    return [a for a in chain.get_atoms() if a.element!='H']

def sasa_by_res(structure):
    sr=ShrakeRupley(n_points=200)
    sr.compute(structure, level="R")
    out={}
    for res in structure.get_residues():
        if res.id[0]==" ":
            out[(res.get_parent().id,res.id[1],res.id[2])]=res.sasa
    return out

def analyze(cif, complexes):
    base=load(cif)
    model=base[0]
    chains={c.id:c for c in model}
    # sequences
    seqs={cid:chain_seq(c) for cid,c in chains.items()}
    results={"cif":cif,"sequences":seqs,"complexes":{}}
    for name,(ag,hc,lc) in complexes.items():
        agc,hchain,lchain=chains[ag],chains[hc],chains[lc]
        # ---- contacts (heavy atoms <=4.5A) ----
        ag_atoms=heavy_atoms(agc); ab_atoms=heavy_atoms(hchain)+heavy_atoms(lchain)
        tag={}
        for a in heavy_atoms(hchain): tag[a]=("H",a)
        for a in heavy_atoms(lchain): tag[a]=("L",a)
        tree=cKDTree([a.coord for a in ab_atoms])
        pairs=tree.query_pairs(0)  # noop
        contacts=tree.query_ball_point([a.coord for a in ag_atoms],4.5)
        res_pairs=set(); ag_res_contact={}; ab_res_contact={}
        atom_pair_count=0
        for aa,idxs in zip(ag_atoms,contacts):
            for j in idxs:
                ba=ab_atoms[j]
                d=float(np.linalg.norm(aa.coord-ba.coord))
                if d<=4.5:
                    atom_pair_count+=1
                    akey=(aa.get_parent().id[1],aa.get_parent().id[2])
                    bkey=(tag[ba][0],ba.get_parent().id[1],ba.get_parent().id[2])
                    res_pairs.add((akey,bkey,round(d,2)))
                    ag_res_contact.setdefault(akey,[]).append(d)
                    ab_res_contact.setdefault(bkey,[]).append(d)
        # ---- SASA / BSA ----
        s_full=load(cif)[0]
        for cid in [x.id for x in s_full]:
            if cid not in (ag,hc,lc): s_full.detach_child(cid)
        s_ag=load(cif)[0]
        for cid in [x.id for x in s_ag]:
            if cid!=ag: s_ag.detach_child(cid)
        s_ab=load(cif)[0]
        for cid in [x.id for x in s_ab]:
            if cid not in (hc,lc): s_ab.detach_child(cid)
        full=sasa_by_res(s_full); ags=sasa_by_res(s_ag); abs_=sasa_by_res(s_ab)
        bsa_rows=[]
        for (cid,num,ins),v in full.items():
            iso = ags.get((cid,num,ins),0.0) if cid==ag else abs_.get((cid,num,ins),0.0)
            d=iso-v
            if d>0.5:
                bsa_rows.append((cid,num,ins,round(d,1),round(v,1)))
        total_bsa=sum(r[3] for r in bsa_rows)
        results["complexes"][name]={
          "atom_pairs_le4.5":atom_pair_count,
          "residue_contact_pairs":sorted([(a,b,d) for (a,b,d) in res_pairs],key=lambda x:(x[0][0],x[1][1])),
          "ag_contact_residues":[list(k) for k in sorted(ag_res_contact)],
          "ab_contact_residues":[list(k) for k in sorted(ab_res_contact)],
          "bsa_rows":bsa_rows,"total_bsA_A2":round(total_bsa,1),
        }
    return results

res=analyze("pdb/4OGY.cif",{"copy1":("A","H","L"),"copy2":("B","M","N")})
json.dump(res,open("interface_4OGY.json","w"),indent=1)
print("chains/sequence lengths:")
for k,v in res["sequences"].items(): print(" ",k,len(v),v[:25]+"...")
for cname,c in res["complexes"].items():
    print("\n==",cname,"==")
    print("atom pairs <=4.5A:",c["atom_pairs_le4.5"])
    print("total per-residue BSA (sum dSASA), A^2:",c["total_bsA_A2"])
    print("antigen contact residues:",[r[0] for r in c["ag_contact_residues"]])
    print("antibody contact residues:")
    for r in c["ab_contact_residues"]: print("   ",r)
