from Bio.PDB import FastMMCIFParser
import warnings
warnings.filterwarnings("ignore")
for pdb in ["8QYR","8QYQ","9GZ2","9GZ1"]:
    s=FastMMCIFParser(QUIET=True).get_structure(pdb,f"/app/data/rcsb/{pdb}.cif")
    print("="*80); print(pdb, "models:",len(s))
    m=next(s.get_models())
    for ch in m:
        res=list(ch.get_residues())
        het=[r for r in res if r.id[0]!=" "]
        names=sorted(set(r.resname for r in het))
        aa=[r for r in res if r.id[0]==" "]
        first=aa[0].id[1] if aa else None; last=aa[-1].id[1] if aa else None
        print(f" chain {ch.id}: {len(aa)} aa (num {first}..{last}), het: {names}")
