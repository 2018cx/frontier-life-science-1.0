import json, warnings
warnings.filterwarnings("ignore")
import numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
d=json.load(open("interface_detail.json")); r=d["r1"]
label2uni={int(k):v for k,v in d["label2uni"].items()}
kab=json.load(open("anarci_numbering.json"))
mmd=MMCIF2Dict("pdb/4OGY.cif"); lmap={}
for aus,ins,aas,ls in zip(mmd["_atom_site.auth_seq_id"],mmd["_atom_site.pdbx_PDB_ins_code"],
                          mmd["_atom_site.auth_asym_id"],mmd["_atom_site.label_seq_id"]):
    if ls not in ("?","."): lmap[(aas,int(aus),ins if ins!="?" else " ")]=int(ls)
m=MMCIFParser(QUIET=True).get_structure("x","pdb/4OGY.cif")[0]
res_by_label={}
for res in m["A"]:
    if res.id[0]==" ": res_by_label[lmap[("A",res.id[1],res.id[2])]]=res
ser=res_by_label[188]["OG"]; s1=res_by_label[182]["OD1"]
bsa={(c,l):v for c,l,v in r["bsa_rows"]}
print("ANTIGEN EPITOPE (chain A, 4OGY copy1):")
print(f"{'lab':>4} {'UniProt':>7} {'res':>4} {'BSA':>6} {'dSer578':>8} {'dAsp572':>8}")
epi=[]
for lab in r["ag_label_positions"]:
    res=res_by_label[lab]; up=label2uni[lab]
    dser=min(float(np.linalg.norm(a.coord-ser.coord)) for a in res if a.element!="H")
    dasp=min(float(np.linalg.norm(a.coord-s1.coord)) for a in res if a.element!="H")
    b=bsa.get(("A",lab),0.0)
    epi.append((lab,up,res.get_resname(),b,dser,dasp))
    print(f"{lab:>4} {up:>7} {res.get_resname():>4} {b:>6.1f} {dser:>8.2f} {dasp:>8.2f}")
cleft=[e for e in epi if e[4]<=12.0]
print(f"\nepitope residues within 12A of catalytic Ser578 OG: {len(cleft)}/37")
print("their UniProt positions:",sorted(e[1] for e in cleft))
print("antigen BSA total:",round(sum(v for (c,l),v in bsa.items() if c=='A'),1))
print("antibody BSA total:",round(sum(v for (c,l),v in bsa.items() if c in ('H','L')),1))
print("\nPARATOPE with Kabat mapping:")
for chain in ("H","L"):
    s2k={int(k):tuple(v) for k,v in kab[chain]["seq2kabat"].items()}
    for c,lab in r["ab_positions"]:
        if c!=chain: continue
        res=mm=None
        for rr in m[chain]:
            if rr.id[0]==" " and lmap[(chain,rr.id[1],rr.id[2])]==lab: res=rr
        k=s2k.get(lab)
        region="framework"
        if chain=="H":
            if 31<=k[0]<=35: region="CDR-H1"
            elif 50<=k[0]<=65: region="CDR-H2"
            elif 95<=k[0]<=102: region="CDR-H3"
        else:
            if 24<=k[0]<=34: region="CDR-L1"
            elif 50<=k[0]<=56: region="CDR-L2"
            elif 89<=k[0]<=97: region="CDR-L3"
        print(f" {chain} label{lab:>3} {res.get_resname():>4} Kabat{k} BSA={bsa.get((chain,lab),0):6.1f} {region}")
# CDR contribution to BSA
print("\nBSA by antibody chain:",{ch:round(sum(v for (c,l),v in bsa.items() if c==ch),1) for ch in ("H","L")})
json.dump({"epitope":epi,"cleft_12A_uniprot":sorted(e[1] for e in cleft)},open("epitope_table.json","w"),indent=1)
