import sys, warnings
warnings.filterwarnings("ignore")
from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
p=sys.argv[1]
s=MMCIFParser(QUIET=True).get_structure(p, f"data/{p}.cif")
m=next(s.get_models())
print("structure", p, "chains:")
for ch in m:
    res=list(ch.get_residues())
    het=[r for r in res if r.id[0] in ("H_","W")]
    aa=[r for r in res if r.id[0]==" "]
    names=set(r.get_resname() for r in het)
    print(" chain", ch.id, "AA residues", len(aa),
          "first/last AA (auth):", (aa[0].id[1], aa[-1].id[1]) if aa else None,
          "het:", names)
    for r in het:
        if r.get_resname() in ("72Q","79A","86D","HNJ","A1I0H","ULD"):
            occ=[a.get_occ() for a in r]
            bf=[round(a.get_bfactor(),1) for a in r]
            print("   LIGAND", r.get_resname(), r.id, "natoms", len(list(r)), "occ set", set(occ), "B range", (min(bf),max(bf)))
