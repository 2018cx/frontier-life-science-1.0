#!/usr/bin/env python3
"""Compare native TTR tetramer (3TCT) with ex vivo amyloid fibril protomers."""
import json, math
from collections import defaultdict
import numpy as np
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

AA={"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
    "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
    "THR":"T","TRP":"W","TYR":"Y","VAL":"V"}

def ca_map(model, chain_id):
    m={}
    for res in model[chain_id].get_residues():
        if res.id[0]!=" ": continue
        if "CA" in res:
            m[res.id[1]] = res["CA"]
    return m

def ca_coords(model, chain_id):
    m=ca_map(model, chain_id)
    return {k: m[k].get_vector().get_array() for k in m}

def kabsch_rmsd(P, Q):
    """RMSD after optimal superposition of P onto Q. Both Nx3."""
    Pc=P-P.mean(0); Qc=Q-Q.mean(0)
    C=Pc.T@Qc
    V,S,Wt=np.linalg.svd(C)
    d=np.sign(np.linalg.det(V@Wt))
    U=V @ np.diag([1,1,d]) @ Wt
    Prot=Pc@U
    diff=Prot-Qc
    rmsd=math.sqrt(float((diff**2).sum()/len(P)))
    return rmsd

def first(d,name):
    v=d[name]
    return v[0] if isinstance(v,list) else v

def assembly_ca(path):
    """Return CA coords for tetramer subunits using assembly ops. chain letters A,B."""
    d=MMCIF2Dict(path)
    cell=tuple(float(first(d,k)) for k in ["_cell.length_a","_cell.length_b","_cell.length_c",
        "_cell.angle_alpha","_cell.angle_beta","_cell.angle_gamma"])
    a,b,c,alpha,beta,gamma=cell
    alpha,beta,gamma=map(math.radians,(alpha,beta,gamma))
    cos_a,cos_b,cos_g=math.cos(alpha),math.cos(beta),math.cos(gamma)
    sin_g=math.sin(gamma)
    vol=a*b*c*math.sqrt(max(0,1-cos_a**2-cos_b**2-cos_g**2+2*cos_a*cos_b*cos_g))
    M=np.array([
        [a,b*cos_g,c*cos_b],
        [0,b*sin_g,c*(cos_a-cos_b*cos_g)/sin_g],
        [0,0,vol/(a*b*sin_g)],
    ])
    ids=d["_pdbx_struct_oper_list.id"]
    if isinstance(ids,str): ids=[ids]
    def col(name):
        v=d[name]
        return [v] if isinstance(v,str) else list(v)
    mats=["matrix[1][1]","matrix[1][2]","matrix[1][3]","vector[1]",
          "matrix[2][1]","matrix[2][2]","matrix[2][3]","vector[2]",
          "matrix[3][1]","matrix[3][2]","matrix[3][3]","vector[3]"]
    cols={m:col(f"_pdbx_struct_oper_list.{m}") for m in mats}
    ops={}
    for i,oid in enumerate(ids):
        R=np.array([[float(cols["matrix[1][1]"][i]),float(cols["matrix[1][2]"][i]),float(cols["matrix[1][3]"][i])],
                    [float(cols["matrix[2][1]"][i]),float(cols["matrix[2][2]"][i]),float(cols["matrix[2][3]"][i])],
                    [float(cols["matrix[3][1]"][i]),float(cols["matrix[3][2]"][i]),float(cols["matrix[3][3]"][i])]])
        t=np.array([float(cols["vector[1]"][i]),float(cols["vector[2]"][i]),float(cols["vector[3]"][i])])
        ops[str(oid)]=(R,t)
    st=MMCIFParser(QUIET=True).get_structure("t", path)[0]
    out={}
    for opid,(R,t) in ops.items():
        for ch in st:
            if ch.id not in ("A","B"): continue
            coords={}
            seq={}
            for res in ch.get_residues():
                if res.id[0]!=" " or "CA" not in res: continue
                xyz=res["CA"].get_vector().get_array()
                frac=np.linalg.solve(M, xyz)
                cart=M@(R@frac+t)
                coords[int(res.id[1])]=cart
                seq[int(res.id[1])]=AA.get(res.resname,"X")
            out[f"{ch.id}{opid}"]={"ca":coords,"seq":seq}
    return out

def pairwise_within(coords, cutoff=8.0):
    keys=sorted(coords)
    xyz=np.stack([coords[k] for k in keys])
    n=len(keys)
    pairs=[]
    for i in range(n):
        d=np.linalg.norm(xyz[i+1:]-xyz[i], axis=1)
        for j,dd in enumerate(d, start=i+1):
            if dd<=cutoff:
                pairs.append((keys[i], keys[j], float(dd)))
    return pairs

def contact_map_similarity(pairs_a, pairs_b, residues):
    sa=set((a,b) for a,b,_ in pairs_a if a in residues and b in residues)
    sb=set((a,b) for a,b,_ in pairs_b if a in residues and b in residues)
    if not sa and not sb: return None
    inter=len(sa&sb); union=len(sa|sb)
    return {"n_a":len(sa),"n_b":len(sb),"jaccard": inter/union if union else None, "shared": inter}

def main():
    native=assembly_ca("/tmp/3TCT.cif")
    print("native subunits", {k: (min(v['ca']), max(v['ca']), len(v['ca'])) for k,v in native.items()})
    # monomer reference A1
    ref=native["A1"]["ca"]
    # intra-monomer contact map
    ref_pairs=pairwise_within(ref, 8.0)
    # inter-subunit CA contacts in tetramer: between A1 and others
    inter_counts={}
    for other in native:
        if other=="A1": continue
        # min CA distance per residue of A1 to other
        oxyz=np.stack(list(native[other]["ca"].values()))
        okeys=list(native[other]["ca"].keys())
        nclose=0
        close_res=[]
        for res,xyz in ref.items():
            d=np.linalg.norm(oxyz-xyz, axis=1).min()
            if d<=8:
                nclose+=1
                close_res.append((res, okeys[int(np.argmin(np.linalg.norm(oxyz-xyz,axis=1)))], round(float(d),2)))
        inter_counts[other]=nclose
        print(f"A1 CA contacts <=8A to {other}: {nclose}")
    # V30 position
    print("native V30 CA exists", 30 in ref)

    results={}
    for pid, chains in [("8ADE", list("ABCDEFG")), ("6SDZ", list("ABCDEFGHIJK")), ("8G9R", list("ABCDE")), ("8E7D", list("ABCDE"))]:
        st=MMCIFParser(QUIET=True).get_structure(pid, f"/tmp/{pid}.cif")[0]
        print("\n====", pid)
        # sequence identity at structured positions vs native A1
        # use chain A as representative, but also compare all chains to native monomer
        rmsds=[]
        jacs=[]
        seq_ids=[]
        v30=[]
        # also inter-chain within one fibril layer: chains are stacked layers? 
        # For amyloid, successive chains are often translational copies along fibril axis.
        # Measure CA RMSD of each chain to native monomer on shared residues.
        for cid in chains:
            cm=ca_map(st, cid)
            coords={k: cm[k].get_vector().get_array() for k in cm}
            shared=sorted(set(coords)&set(ref))
            if len(shared)<20: 
                continue
            P=np.stack([coords[k] for k in shared])
            Q=np.stack([ref[k] for k in shared])
            rmsd=kabsch_rmsd(P,Q)
            rmsds.append(rmsd)
            pairs=pairwise_within(coords, 8.0)
            jac=contact_map_similarity(pairs, ref_pairs, set(shared))
            jacs.append(jac["jaccard"])
            # sequence
            same=0
            for k in shared:
                # residue name
                res=st[cid][k] if k in [r.id[1] for r in st[cid]] else None
            # get seq
            seq={}
            for res in st[cid].get_residues():
                if res.id[0]==" " and res.id[1] in shared:
                    seq[res.id[1]]=AA.get(res.resname,"X")
            ident=sum(1 for k in shared if seq.get(k)==native["A1"]["seq"].get(k))/len(shared)
            seq_ids.append(ident)
            if 30 in coords:
                aa=seq.get(30)
                v30.append(aa)
        print(f"  chains {len(rmsds)} CA-RMSD to native monomer: median {np.median(rmsds):.2f} min {np.min(rmsds):.2f} max {np.max(rmsds):.2f}")
        print(f"  contact-map Jaccard (8A CA): median {np.median(jacs):.3f}")
        print(f"  sequence identity on shared CA: median {np.median(seq_ids):.3f}")
        print(f"  residue 30 aa observed: {Counter_safe(v30)}")
        # cross-beta: consecutive CA distance distribution vs native
        # native i to i+1 ~3.8
        def consec(coords):
            ks=sorted(coords)
            ds=[]
            for a,b in zip(ks, ks[1:]):
                if b==a+1:
                    ds.append(float(np.linalg.norm(coords[b]-coords[a])))
            return ds
        nat_d=consec(ref)
        fib_d=consec(ca_coords(st, chains[0]))
        print(f"  consec CA median native {np.median(nat_d):.2f} fibril chainA {np.median(fib_d):.2f}")
        # fraction of long steps >4.5 (chain breaks) already excluded by b==a+1 only if residues present
        # secondary structure proxy: CA i to i+2 distance. Beta ~6.0-6.7, helix ~5.1
        def i2(coords):
            ks=set(coords)
            ds=[]
            for a in coords:
                if a+2 in ks:
                    ds.append(float(np.linalg.norm(coords[a+2]-coords[a])))
            return np.array(ds)
        n2=i2(ref); f2=i2(ca_coords(st, chains[0]))
        print(f"  CA i,i+2 median native {np.median(n2):.2f} fibril {np.median(f2):.2f}")
        print(f"  fraction i,i+2 in beta-like 6.0-7.2: native {np.mean((n2>=6)&(n2<=7.2)):.2f} fibril {np.mean((f2>=6)&(f2<=7.2)):.2f}")
        # inter-protomer contacts along stack: chain A vs B
        if len(chains)>=2:
            cA=ca_coords(st, chains[0]); cB=ca_coords(st, chains[1])
            shared=sorted(set(cA)&set(cB))
            # centroid separation
            sep=float(np.linalg.norm(np.mean([cA[k] for k in shared],0)-np.mean([cB[k] for k in shared],0)))
            # same-residue CA distance (stack rise if chains are copies)
            same=np.array([np.linalg.norm(cA[k]-cB[k]) for k in shared])
            print(f"  chainA-B centroid sep {sep:.2f} median same-residue CA dist {np.median(same):.2f}")
            # contacts between different residues
            ncross=0
            Bxyz=np.stack([cB[k] for k in shared])
            for k in shared:
                d=np.linalg.norm(Bxyz-cA[k], axis=1)
                if (d<=6).any():
                    ncross+=1
            print(f"  residues in A with a CA within 6A of chain B: {ncross}/{len(shared)}")
        # Does any fibril chain preserve native dimer pairing? 
        # Native dimer A1-B1 has many specific cross contacts. Compare contact partner identity.
        # Build native cross-contact set between A1 and B1: pairs of residue numbers with CA<=8
        def cross_pairs(c1,c2,cut=8):
            s=set()
            keys2=list(c2)
            xyz2=np.stack([c2[k] for k in keys2])
            for k,xyz in c1.items():
                d=np.linalg.norm(xyz2-xyz,axis=1)
                for j,dd in enumerate(d):
                    if dd<=cut:
                        a,b=sorted((k, keys2[j]))
                        s.add((a,b, "same" if k==keys2[j] else "diff"))
            return s
        nat_cross=set()
        cBnat=native["B1"]["ca"]
        for k,xyz in ref.items():
            for k2,xyz2 in cBnat.items():
                if np.linalg.norm(xyz-xyz2)<=8:
                    nat_cross.add((k,k2))
        # fibril: chain A vs chain B may be a stack not a dimer. Compare jaccard of residue-number pairs
        if len(chains)>=2:
            fib_cross=set()
            cA=ca_coords(st, chains[0]); cB=ca_coords(st, chains[1])
            for k,xyz in cA.items():
                for k2,xyz2 in cB.items():
                    if np.linalg.norm(xyz-xyz2)<=8:
                        fib_cross.add((k,k2))
            inter=len(nat_cross & fib_cross); union=len(nat_cross|fib_cross)
            print(f"  native dimer CA-pairs {len(nat_cross)} fibril A-B pairs {len(fib_cross)} jaccard {inter/union if union else None:.3f} shared {inter}")
        results[pid]={
            "median_rmsd_to_native_monomer": float(np.median(rmsds)),
            "min_rmsd": float(np.min(rmsds)),
            "max_rmsd": float(np.max(rmsds)),
            "median_contact_jaccard": float(np.median(jacs)),
            "median_seq_identity": float(np.median(seq_ids)),
            "res30": v30,
            "n_chains": len(rmsds),
        }
    json.dump(results, open("/app/analysis/tables/fibril_comparison.json","w"), indent=2)
    print("\nsaved")

def Counter_safe(xs):
    from collections import Counter
    return dict(Counter(xs))

if __name__=="__main__":
    main()
