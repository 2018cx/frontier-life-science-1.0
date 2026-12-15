from Bio.PDB import FastMMCIFParser
import warnings, numpy as np, json
warnings.filterwarnings("ignore")
b2h={int(v):int(k) for k,v in json.load(open("/app/data/uniprot/human2bovine.json")).items()}
def load(p): return next(FastMMCIFParser(QUIET=True).get_structure(p,f"/app/data/rcsb/{p}.cif").get_models())
def contacts(pdb,chain,lig="XB2",bov=False,cut=4.5):
    m=load(pdb); ch=m[chain]
    la=[a for r in ch.get_residues() if r.resname==lig for a in r if a.element!="H"]
    out={}
    for r in ch.get_residues():
        if r.id[0]!=" ": continue
        ds=[np.linalg.norm(pa.get_coord()-x.get_coord()) for pa in r if pa.element!="H" for x in la]
        if ds and min(ds)<=cut: out[(b2h.get(r.id[1]) if bov else r.id[1])]=round(float(min(ds)),2)
    lc=np.mean([x.get_coord() for x in la],axis=0)
    return out,lc
ref,_=contacts("9GZ2","A")
print("reference 9GZ2 pocket (human cryo-EM primed):",sorted(ref))
for pdb,chains,bov in [("8QYR",["B"],True),("8QYQ",["A","B"],True),("9GZ1",["A","B"],False),("9GZ2",["A"],False)]:
    for ch in chains:
        c,lc=contacts(pdb,ch,bov=bov)
        inter=set(c)&set(ref)
        print(f"{pdb} chain {ch}: n_contact={len(c)} shared_with_ref={len(inter)} J={len(set(c)&set(ref))/len(set(c)|set(ref)):.2f} triad168/711/712={[c.get(k) for k in (168,711,712)]}")
# key H-bond triad distances in every head
print("\nH-bond triad min distances in each structure/head:")
for pdb,chains,bov in [("8QYR",["B"],True),("8QYQ",["A","B"],True),("9GZ1",["A","B"],False),("9GZ2",["A"],False)]:
    for ch in chains:
        c,_=contacts(pdb,ch,bov=bov)
        print(f"  {pdb}.{ch}: D168={c.get(168)} N711={c.get(711)} R712={c.get(712)} P710={c.get(710)} R721={c.get(721)} E774={c.get(774)}")
