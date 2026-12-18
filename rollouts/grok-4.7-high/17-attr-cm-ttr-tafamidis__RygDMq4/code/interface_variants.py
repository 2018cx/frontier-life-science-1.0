#!/usr/bin/env python3
"""Map ClinVar TTR missense variants onto 3TCT tetramer interfaces."""
import json, math
from collections import defaultdict, Counter
import numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial import cKDTree
from scipy.stats import fisher_exact, mannwhitneyu

AA = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
      "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
      "THR":"T","TRP":"W","TYR":"Y","VAL":"V"}

def first(d, name):
    v=d[name]
    return v[0] if isinstance(v, list) else v

def frac_to_orth(cell):
    a,b,c,alpha,beta,gamma=cell
    alpha,beta,gamma=map(math.radians,(alpha,beta,gamma))
    cos_a,cos_b,cos_g=math.cos(alpha),math.cos(beta),math.cos(gamma)
    sin_g=math.sin(gamma)
    vol=a*b*c*math.sqrt(1-cos_a**2-cos_b**2-cos_g**2+2*cos_a*cos_b*cos_g)
    return np.array([
        [a, b*cos_g, c*cos_b],
        [0, b*sin_g, c*(cos_a-cos_b*cos_g)/sin_g],
        [0, 0, vol/(a*b*sin_g)],
    ])

def load_ops(path):
    d=MMCIF2Dict(path)
    cell=tuple(float(first(d,k)) for k in ["_cell.length_a","_cell.length_b","_cell.length_c",
        "_cell.angle_alpha","_cell.angle_beta","_cell.angle_gamma"])
    M=frac_to_orth(cell)
    ids=d["_pdbx_struct_oper_list.id"]
    if isinstance(ids,str): ids=[ids]
    def col(name):
        v=d[name]
        return [v] if isinstance(v,str) else list(v)
    mats=["matrix[1][1]","matrix[1][2]","matrix[1][3]","vector[1]",
          "matrix[2][1]","matrix[2][2]","matrix[2][3]","vector[2]",
          "matrix[3][1]","matrix[3][2]","matrix[3][3]","vector[3]"]
    cols={m: col(f"_pdbx_struct_oper_list.{m}") for m in mats}
    ops={}
    for i,oid in enumerate(ids):
        R=np.array([
            [float(cols["matrix[1][1]"][i]), float(cols["matrix[1][2]"][i]), float(cols["matrix[1][3]"][i])],
            [float(cols["matrix[2][1]"][i]), float(cols["matrix[2][2]"][i]), float(cols["matrix[2][3]"][i])],
            [float(cols["matrix[3][1]"][i]), float(cols["matrix[3][2]"][i]), float(cols["matrix[3][3]"][i])],
        ])
        t=np.array([float(cols["vector[1]"][i]), float(cols["vector[2]"][i]), float(cols["vector[3]"][i])])
        ops[str(oid)]=(R,t)
    return M, ops

def atoms_of(path, ligand_names=None, alt_keep="A"):
    M, ops = load_ops(path)
    st=MMCIFParser(QUIET=True).get_structure("x", path)[0]
    rec=[]
    for opid,(R,t) in ops.items():
        for ch in st:
            if ch.id not in ("A","B","1","2"): continue
            for res in ch.get_residues():
                is_het = res.id[0] != " "
                if is_het:
                    if not ligand_names or res.resname not in ligand_names:
                        continue
                    if opid!="1":
                        continue
                for atom in res.get_atoms():
                    el=(atom.element or atom.get_name()[0]).upper()
                    if el=="H": continue
                    candidates=[atom]
                    if atom.is_disordered():
                        candidates=list(atom.disordered_get_list())
                    for at in candidates:
                        alt=at.get_altloc()
                        if is_het and alt not in (alt_keep, " "):
                            continue
                        if (not is_het) and alt not in ("A"," "):
                            # keep one conformation
                            if alt not in ("A"," "):
                                continue
                        xyz=at.get_vector().get_array()
                        frac=np.linalg.solve(M, xyz)
                        cart=M@(R@frac + t)
                        rec.append({
                            "sub": f"{ch.id}{opid}",
                            "resname": res.resname,
                            "resseq": int(res.id[1]),
                            "aa": AA.get(res.resname, "X"),
                            "atom": at.get_name().strip(),
                            "elem": el,
                            "xyz": cart,
                            "het": is_het,
                        })
    return rec

def min_inter_subunit(records, cutoff=5.0):
    """For each residue on each subunit, min heavy-atom distance to any other subunit."""
    by=defaultdict(list)
    for i,r in enumerate(records):
        if not r["het"]:
            by[r["sub"]].append(i)
    xyz=np.stack([r["xyz"] for r in records])
    # index of non-het
    out={}  # (sub,resseq) -> min dist, partner sub
    subs=sorted(by)
    for s in subs:
        others=[i for ss in subs if ss!=s for i in by[ss]]
        oxyz=xyz[others]
        tree=cKDTree(oxyz)
        # group residue atoms
        res_idx=defaultdict(list)
        for i in by[s]:
            res_idx[records[i]["resseq"]].append(i)
        for resseq, idxs in res_idx.items():
            best=99.0
            partner=None
            for i in idxs:
                d,j=tree.query(xyz[i], k=1)
                if d<best:
                    best=float(d)
                    partner=records[others[j]]["sub"]
            out[(s,resseq)] = (best, partner)
    return out

def main():
    rec=atoms_of("/tmp/3TCT.cif", ligand_names={"3MI"})
    prot=[r for r in rec if not r["het"]]
    print("prot", len(prot), "subs", Counter(r["sub"] for r in prot))
    inter=min_inter_subunit(prot, 5.0)
    # use reference subunit A1 (most complete)
    # residue sequence check vs uniprot mature
    uni=json.load(open("/app/data/raw/ttr_uniprot.json"))["sequence"]["value"]
    mature=uni[20:]  # 1-indexed mature position = index+1, and pdb resseq matches mature
    # verify
    a1=defaultdict(str)
    for r in prot:
        if r["sub"]=="A1":
            a1[r["resseq"]]=r["aa"]
    mism=0
    for pos,aa in sorted(a1.items()):
        if pos<1 or pos>len(mature) or mature[pos-1]!=aa:
            mism+=1
            if mism<8:
                print("mismatch", pos, aa, "mature", mature[pos-1] if 1<=pos<=len(mature) else None)
    print("mismatches A1 vs mature", mism, "covered", len(a1), "of", len(mature))

    # per residue min distance averaged across subunits that have it
    res_dist={}
    partners=defaultdict(Counter)
    for (sub,resseq),(dist,partner) in inter.items():
        res_dist.setdefault(resseq, []).append(dist)
        if dist<=5:
            partners[resseq][partner[-2] if False else partner[0]] += 1
            # partner subunit letter
    # classify interface: min dist <= 4.5 A to another subunit (any atom)
    iface=set()
    dist_mean={}
    for resseq, ds in res_dist.items():
        dist_mean[resseq]=float(np.mean(ds))
        if min(ds)<=4.5:
            iface.add(resseq)
    print("interface residues <=4.5A", len(iface), "of", len(dist_mean))

    # which interface: AB-like vs AA-like using A1 partners
    # From earlier BSA, A1-B1 is strong dimer, A1-A2 weaker tetramer
    def partner_class(resseq):
        # look at A1 contacts
        hits=[]
        for (sub,rs),(dist,partner) in inter.items():
            if rs==resseq and sub=="A1" and dist<=4.5:
                hits.append((partner, dist))
        return hits

    # clinvar
    rows=json.load(open("/app/analysis/tables/clinvar_parsed.json"))
    PATH={"Pathogenic","Likely pathogenic","Pathogenic/Likely pathogenic"}
    BEN={"Benign","Likely benign","Benign/Likely benign"}
    # unique missense by (pos,ref,alt) keeping strongest class
    rank={"Pathogenic":3,"Pathogenic/Likely pathogenic":2,"Likely pathogenic":1,
          "Benign":3,"Benign/Likely benign":2,"Likely benign":1}
    best={}
    for r in rows:
        if not r["pos"] or "missense" not in (r["mol"] or ""):
            continue
        if r["class"] not in PATH and r["class"] not in BEN:
            continue
        key=(r["pos"], r["ref"], r["alt"])
        grp="P" if r["class"] in PATH else "B"
        prev=best.get(key)
        if prev is None or rank[r["class"]]>rank[prev["class"]]:
            best[key]={**r, "grp": grp}
    # validate ref matches mature sequence. ClinVar protein_change is on NP_000362 which is precursor (147)
    # F115L: precursor 115 = mature 95? Check titles.
    # Example earlier: F115L and also V30M is famous at precursor? 
    # UniProt V50M is precursor numbering (mature 30). ClinVar V50M was in the pathogenic list.
    # So ClinVar protein_change uses precursor numbering (same as UniProt), NOT mature.
    # Confirm: mature pos = clinvar pos - 20
    print("example checks precursor vs mature")
    for pos,ref,alt in [(50,"V","M"),(142,"V","I"),(30,"C","R"),(122,"V","I")]:
        if 1<=pos<=len(uni):
            print(f"  precursor {ref}{pos}{alt} sequence {uni[pos-1]} mature pos {pos-20} aa {uni[pos-1]}")

    variants=[]
    badref=0
    for (pos,ref,alt), r in best.items():
        if not (1<=pos<=len(uni)) or uni[pos-1]!=ref:
            badref+=1
            continue
        mpos=pos-20
        if mpos not in dist_mean:
            # not in crystal (termini)
            on_iface=None
            d=None
        else:
            on_iface = mpos in iface
            d=dist_mean[mpos]
        variants.append({
            "precursor_pos": pos, "mature_pos": mpos, "ref": ref, "alt": alt,
            "grp": r["grp"], "class": r["class"],
            "on_interface_4.5": on_iface, "mean_min_dist": None if d is None else round(d,3),
            "in_structure": mpos in dist_mean,
        })
    print("variants ref-matched", len(variants), "badref", badref)
    # stats among those in structure
    instr=[v for v in variants if v["in_structure"]]
    def tab(vs):
        # grp x interface
        a=sum(1 for v in vs if v["grp"]=="P" and v["on_interface_4.5"])
        b=sum(1 for v in vs if v["grp"]=="P" and not v["on_interface_4.5"])
        c=sum(1 for v in vs if v["grp"]=="B" and v["on_interface_4.5"])
        d=sum(1 for v in vs if v["grp"]=="B" and not v["on_interface_4.5"])
        return a,b,c,d
    a,b,c,d=tab(instr)
    print(f"path iface {a} non {b}; ben iface {c} non {d}")
    if (a+b)>0 and (c+d)>0:
        oddsr,p=fisher_exact([[a,b],[c,d]])
        print("fisher OR", oddsr, "p", p)
    # position level: a position is pathogenic if any P allele, benign if any B and no P
    posP=set(v["mature_pos"] for v in instr if v["grp"]=="P")
    posB=set(v["mature_pos"] for v in instr if v["grp"]=="B") - posP
    # background: structured residues
    allres=set(dist_mean)
    # enrichment of pathogenic positions on interface vs all other structured residues
    # Fisher's: path positions vs non-path structured
    def enrich(posset, label):
        pi=len(posset & iface)
        pn=len(posset - iface)
        oi=len((allres-posset) & iface)
        on=len((allres-posset) - iface)
        oddsr,p=fisher_exact([[pi,pn],[oi,on]])
        print(f"{label}: iface {pi}/{pi+pn} vs other residues {oi}/{oi+on} OR={oddsr:.3f} p={p:.4g}")
        return pi,pn,oi,on,oddsr,p
    enrich(posP, "pathogenic positions vs rest")
    enrich(posB, "benign-only positions vs rest")
    # distance distribution
    dP=[dist_mean[p] for p in posP]
    dN=[dist_mean[p] for p in allres-posP]
    print("median min-dist path", np.median(dP), "other", np.median(dN), "MW", mannwhitneyu(dP,dN,alternative="less"))

    # Also classify strong dimer interface (partner letter differs? A1 partners B1)
    # A1 contacts: partner sub starting with B and op 1 => dimer; partner A op2 => tetramer weak
    dimer_res=set(); tetra_res=set()
    for (sub,resseq),(dist,partner) in inter.items():
        if sub!="A1" or dist>4.5: continue
        if partner[0]!=sub[0]:
            dimer_res.add(resseq)  # different chain letter: A-B
        else:
            tetra_res.add(resseq)  # same letter different op: A-A'
    print("dimer-interface residues", len(dimer_res), "tetramer-interface", len(tetra_res),
          "both", len(dimer_res & tetra_res))
    enrich(posP & set(dist_mean), "path (repeat)")
    # enrich dimer and tetramer separately
    for name, sset in [("dimer", dimer_res), ("tetramer-axis", tetra_res), ("either", dimer_res|tetra_res)]:
        pi=len(posP & sset); pn=len(posP-sset)
        background=allres
        oi=len((background-posP)&sset); on=len((background-posP)-sset)
        oddsr,p=fisher_exact([[pi,pn],[oi,on]])
        print(f"path on {name}: {pi}/{pi+pn} vs rest {oi}/{oi+on} OR={oddsr:.3f} p={p:.4g}")

    # pocket proximity: min dist from each residue to 3MI (alt A, both sites)
    lig=[r for r in rec if r["het"]]
    lxyz=np.stack([r["xyz"] for r in lig])
    ltree=cKDTree(lxyz)
    pocket_dist={}
    res_idx=defaultdict(list)
    for i,r in enumerate(prot):
        if r["sub"]=="A1":
            res_idx[r["resseq"]].append(r["xyz"])
    for resseq, pts in res_idx.items():
        best=min(float(ltree.query(p,k=1)[0]) for p in pts)
        pocket_dist[resseq]=best
    # residues within 5A of ligand on A1 (will miss the symmetry subunit contribution). 
    # Use all protein atoms distance to ligand, then map by mature resseq (same in all subs)
    res_lig=defaultdict(lambda: 99.0)
    pxyz=np.stack([r["xyz"] for r in prot])
    # for each prot atom query lig
    dists, idxs = ltree.query(pxyz, k=1)
    for r,d in zip(prot, dists):
        if d<res_lig[r["resseq"]]:
            res_lig[r["resseq"]]=float(d)
    near=set(rs for rs,d in res_lig.items() if d<=5.0)
    print("residues within 5A of tafamidis", sorted(near))
    pi=len(posP & near); pn=len(posP-near)
    oi=len((allres-posP)&near); on=len((allres-posP)-near)
    oddsr,p=fisher_exact([[pi,pn],[oi,on]])
    print(f"path within 5A ligand: {pi}/{pi+pn} vs rest {oi}/{oi+on} OR={oddsr:.3f} p={p:.4g}")

    # save residue table
    table=[]
    for rs in sorted(allres):
        table.append({
            "mature_pos": rs,
            "aa": mature[rs-1],
            "mean_min_intersubunit_dist": round(dist_mean[rs],3),
            "interface_4.5": rs in iface,
            "dimer_interface": rs in dimer_res,
            "tetramer_interface": rs in tetra_res,
            "min_dist_to_3MI": round(res_lig[rs],3),
            "near_ligand_5A": rs in near,
            "n_path_missense": sum(1 for v in instr if v["mature_pos"]==rs and v["grp"]=="P"),
            "n_benign_missense": sum(1 for v in instr if v["mature_pos"]==rs and v["grp"]=="B"),
        })
    json.dump({
        "n_interface": len(iface),
        "n_structured": len(allres),
        "n_dimer": len(dimer_res),
        "n_tetra": len(tetra_res),
        "n_path_positions": len(posP),
        "n_benign_positions": len(posB),
        "path_on_iface": len(posP & iface),
        "path_on_dimer": len(posP & dimer_res),
        "path_on_tetra": len(posP & tetra_res),
        "path_near_ligand": len(posP & near),
    }, open("/app/analysis/tables/interface_stats.json","w"), indent=2)
    json.dump(table, open("/app/analysis/tables/residue_interface.json","w"), indent=2)
    json.dump(variants, open("/app/analysis/tables/variants_mapped.json","w"), indent=2)
    print("saved")

if __name__=="__main__":
    main()
