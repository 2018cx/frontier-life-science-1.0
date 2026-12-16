"""Link 2 quantification on the erenumab Fab-CGRP receptor ECD crystal structure 6UMG (copy 1: Fab H/L, CALCRL C, RAMP1 R).
Buried surface area from Shrake-Rupley SASA (probe 1.4 A, heavy atoms) of isolated vs complexed partners,
computed independently for the two copies in the asymmetric unit."""
import pandas as pd
from Bio.PDB import MMCIFParser, ShrakeRupley, Structure, Model
P=MMCIFParser(QUIET=True)
def heavy_sasa(entity,level):
    ShrakeRupley(probe_radius=1.4,n_points=300).compute(entity,level=level)
    return sum(a.sasa for a in entity.get_atoms() if a.element!="H")
def complex_sasa(chains):
    st=P.get_structure("s","/app/data/raw/pdb/6UMG.cif")
    S=Structure.Structure("c"); M=Model.Model(0); S.add(M)
    for ch in chains: M.add(st[0][ch])
    return heavy_sasa(S,"S")
def sep_sasa(chains):
    st=P.get_structure("s","/app/data/raw/pdb/6UMG.cif")
    return sum(heavy_sasa(st[0][ch],"R") for ch in chains)
out=[]
for fab,rec,label in ((("H","L"),("C","R"),"copy1"),(("h","l"),("c","r"),"copy2")):
    ab=sep_sasa(fab); rx=sep_sasa(rec); cx=complex_sasa(fab+rec); rx_in=complex_sasa(rec)
    bsa=(ab+rx-cx)/2
    print(f"{label}: SASA Fab {ab:.0f} A^2 + receptor ECDs {rx:.0f} A^2; complex {cx:.0f} A^2; buried surface (one side) {bsa:.0f} A^2; of which on the receptor ECDs {rx-rx_in:.0f} A^2")
    out.append((label,ab,rx,cx,bsa,rx-rx_in))
pd.DataFrame(out,columns=["copy","sasa_fab","sasa_receptor","sasa_complex","buried_A2","receptor_buried_A2"]).to_csv("/app/analysis/tables/link2_6UMG_buried_surface.csv",index=False)
