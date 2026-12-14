import gzip, json, sys
import numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1

CUT = 4.5  # heavy-atom contact cutoff, Angstrom

def load(pdb):
    with gzip.open(f"pdb/{pdb}.cif.gz","rt") as fh:
        return MMCIFParser(QUIET=True).get_structure(pdb, fh)

def heavy_atoms(chain, res, want_het=False):
    ats=[]
    for a in chain.get_atoms():
        if a.element=="H": continue
        rn=a.get_parent().get_id()
        if rn[0] != " ": continue  # skip hetero/water
        ats.append(a)
    return ats

def contact_residues(chain_a, chain_b, cut=CUT):
    """residues of chain_a within cut of any heavy atom of chain_b"""
    A=[a for a in chain_a.get_atoms() if a.element!="H" and a.get_parent().get_id()[0]==" "]
    B=[a for a in chain_b.get_atoms() if a.element!="H" and a.get_parent().get_id()[0]==" "]
    coordsB=np.array([a.coord for a in B])
    hits={}
    for a in A:
        d=np.sqrt(((coordsB-a.coord)**2).sum(axis=1))
        m=d.min()
        if m<=cut:
            r=a.get_parent()
            key=(r.get_id()[1], r.get_resname())
            hits.setdefault(key,[]).append(float(m))
    return {f"{resn}{num}": round(min(v),2) for (num,resn),v in sorted(hits.items())}

def chain_sasa(structure, chains):
    sr=ShrakeRupley(n_points=200)
    # compute on a copy selection: easiest = compute whole structure SASA, then sum
    sr.compute(structure[0], level="R")
    out={}
    for cid in chains:
        tot=0.0; per={}
        for r in structure[0][cid].get_residues():
            if r.get_id()[0]!=" ": continue
            v=r.sasa
            per[r.get_id()[1]]=v
            tot+=v
        out[cid]=(tot,per)
    return out

def main(pdb, pairs):
    s=load(pdb)
    model=s[0]
    print(f"# {pdb} chains:", {c.id: len(list(c.get_residues())) for c in model.get_chains()})
    # SASA in complex
    sasa_complex=chain_sasa(s, [c.id for c in model.get_chains()])
    # isolated SASA: build single-chain structures by re-parsing and deleting others
    res={}
    for ca,cb in pairs:
        ep=contact_residues(model[ca], model[cb])
        print(f"\n## {pdb} {ca}<->{cb} contact residues on {ca}: n={len(ep)}")
        print(", ".join(ep.keys()))
        res[f"{ca}-{cb}"]=ep
    # buried SASA per residue on each chain: re-parse structure with only one chain
    from Bio.PDB import Select, PDBIO
    buried={}
    for cid in [c.id for c in model.get_chains()]:
        s2=load(pdb)
        for c in list(s2[0].get_chains()):
            if c.id!=cid: s2[0].detach_child(c.id)
        sasa_iso=chain_sasa(s2,[cid])[cid][1]
        buried[cid]={}
        for num, iso in sasa_iso.items():
            comp=sasa_complex[cid][1].get(num, np.nan)
            buried[cid][num]=max(0.0, iso-comp)
    json.dump({"contacts":res,"buried_sasa":buried}, open(f"struct_{pdb}_contacts.json","w"), indent=1)
    # summarize buried SASA for contacted residues
    for ca,cb in pairs:
        ep=res[f"{ca}-{cb}"]
        nums=[int("".join(ch for ch in k if ch.isdigit())) for k in ep]
        bs=sum(buried[ca].get(n,0.0) for n in nums)
        print(f"## {pdb} buried SASA on chain {ca} at contact residues: {bs:.1f} A^2")

if __name__=="__main__":
    main("6WGL", [("C","A"),("C","B"),("A","C"),("B","C")])
