import warnings, json; warnings.filterwarnings("ignore")
import numpy as np
from Bio.PDB import MMCIFParser
LIG={"7w80":("72Q","B"),"5tbm":("79A","A"),"5ufp":("86D","A"),"9i64":("A1I0H","A")}
POLAR=("N","O","S")
for pid,(ln,ch) in LIG.items():
    m=next(MMCIFParser(QUIET=True).get_structure(pid,f"data/{pid}.cif").get_models())
    lig=[r for r in m[ch].get_residues() if r.get_resname()==ln][0]
    lp=[a for a in lig if a.element in ("N","O")]
    rows=[]
    for c in m:
        for r in c.get_residues():
            if r.id[0]!=" ": continue
            for a in r:
                if a.element not in ("N","O"): continue
                for la in lp:
                    d=float(np.linalg.norm(a.get_coord()-la.get_coord()))
                    if d<=3.5:
                        rows.append((round(d,2),c.id,r.get_resname(),r.id[1],a.get_name(),la.get_name()))
    rows.sort()
    print("="*80); print(pid, ln, "polar contacts (protein N/O - ligand N/O <=3.5A):")
    for x in rows: print("  ",x)
