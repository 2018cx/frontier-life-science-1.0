import json, warnings, os
import numpy as np
from Bio.PDB import MMCIFParser
from Bio.SVDSuperimposer import SVDSuperimposer
warnings.filterwarnings("ignore")

DATA="/app/analysis/data"
ENTRIES = {
 "4ZAU":("YY3","WT EGFR (title)"),
 "6JXT":("YY3","WT kinase core, surface E865A/E866A/K867A (title)"),
 "6JWL":("YY3","L858R (title)"),
 "6JX0":("YY3","T790M (title)"),
 "6JX4":("YY3","T790M soaked (title)"),
 "7K1H":("YY3","L858R/V948R + allosteric (title)"),
 "6LUD":("YY3","L858R/T790M/C797S (title)"),
 "9BY4":("Q6K","non-covalent osimertinib analog, WT (title)"),
 "7LGS":("Q6K","exon20ins, non-covalent analog (title)"),
}
# WT EGFR reference residues (UniProt P00533 numbering)
WT_POS = {746:"E",747:"L",748:"R",749:"E",750:"A",790:"T",797:"C",858:"L"}
AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
       "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
       "THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
POLAR = {"N","O","S"}

parser = MMCIFParser(QUIET=True)
results = {}

def res_atoms(res):
    return [a for a in res.get_atoms() if a.element != "H"]

def dist(a,b):
    return float(np.linalg.norm(a.get_coord()-b.get_coord()))

for pdb,(lig,note) in ENTRIES.items():
    s = parser.get_structure(pdb, f"{DATA}/{pdb}.cif")
    model = next(s.get_models())
    chains = list(model.get_chains())
    entry = {"note":note,"ligand_ccd":lig,"chains":[], "ligand_instances":[], "residue_identity":{}, "seq_dif":[]}
    # raw struct_ref_seq_dif parse
    with open(f"{DATA}/{pdb}.cif") as fh:
        lines = fh.readlines()
    in_dif=False; cols=[]
    for ln in lines:
        if ln.startswith("_struct_ref_seq_dif."):
            in_dif=True; cols.append(ln.strip().split(".")[1].rstrip()); continue
        if in_dif and ln.startswith("#"): break
        if in_dif and ln.strip() and not ln.startswith("_"):
            entry["seq_dif"].append(ln.strip())
    # protein chains & identity check
    for ch in chains:
        residues = list(ch.get_residues())
        hetflags = {r.id[0] for r in residues}
        prot = [r for r in residues if r.id[0]==" "]
        if not prot: continue
        entry["chains"].append(ch.id)
        idmap={}
        for r in prot:
            num=r.id[1]
            if num in WT_POS:
                idmap[num]=AA3.get(r.get_resname(),"X")
        entry["residue_identity"][ch.id]=idmap
    # ligand instances
    for ch in chains:
        for r in ch.get_residues():
            if r.get_resname()==lig:
                inst={"chain":ch.id,"resseq":r.id[1],"atoms":{}}
                latoms=res_atoms(r)
                # find residue 797 on same chain
                c797=None
                for rr in ch.get_residues():
                    if rr.id[0]==" " and rr.id[1]==797: c797=rr; break
                if c797 is not None:
                    inst["res797"]=c797.get_resname()
                    hook = c797["SG"] if "SG" in c797 else (c797["OG"] if "OG" in c797 else None)
                    if hook is not None:
                        ds=sorted((dist(hook,a),a.get_name()) for a in latoms)
                        inst["hook_atom"]=hook.get_name()
                        inst["nearest_to_hook"]=[{"atom":n,"distance":round(d,3)} for d,n in ds[:5]]
                        inst["min_hook_distance"]=round(ds[0][0],3)
                        inst["covalent_C_S_le2.1"]= bool(hook.get_name()=="SG" and ds[0][0] <= 2.1)
                # contact map: protein residues within 4.0 A (any heavy atom)
                contacts={}
                polar=[]
                for rr in ch.get_residues():
                    if rr.id[0]!=" ": continue
                    md=9e9
                    for pa in res_atoms(rr):
                        for la in latoms:
                            d=dist(pa,la)
                            if d<md: md=d
                            if pa.element in POLAR and la.element in POLAR and d<=3.5:
                                # exclude the covalent bond itself
                                if not (rr.id[1]==797 and pa.get_name()==inst.get("hook_atom") and d<2.1):
                                    polar.append((rr.get_resname()+str(rr.id[1]),pa.get_name(),la.get_name(),round(d,2)))
                    if md<=4.0:
                        contacts[rr.id[1]]=(AA3.get(rr.get_resname(),"?"),round(md,2))
                inst["contact_residues_4A"]=[f"{v[0]}{k}({v[1]})" for k,v in sorted(contacts.items())]
                inst["polar_contacts_3.5A"]=[f"{r}:{a}-{b} {d}A" for r,a,b,d in sorted(set(polar))]
                # warhead geometry (YY3 only): N-C7(=O)-C8=C9
                coords={a.get_name():a.get_coord() for a in latoms}
                if lig=="YY3" and all(k in coords for k in ("C7","C8","C9","O")):
                    inst["C7_O_carbonyl"]=round(float(np.linalg.norm(coords["C7"]-coords["O"])),3)
                    inst["C7_C8"]=round(float(np.linalg.norm(coords["C7"]-coords["C8"])),3)
                    inst["C8_C9"]=round(float(np.linalg.norm(coords["C8"]-coords["C9"])),3)
                entry["ligand_instances"].append(inst)
    results[pdb]=entry

# ---- pocket alignment & ligand RMSD vs WT 4ZAU ----
def pocket_and_ligand(pdb, lig):
    s=parser.get_structure(pdb+"b", f"{DATA}/{pdb}.cif")
    m=next(s.get_models())
    ch=next(c for c in m.get_chains() if any(r.get_resname()==lig for r in c.get_residues()))
    ligres=next(r for r in ch.get_residues() if r.get_resname()==lig)
    lc=np.array([a.get_coord() for a in res_atoms(ligres)])
    ln=[a.get_name() for a in res_atoms(ligres)]
    # pocket = protein residues within 5A of ligand
    pset=set()
    for rr in ch.get_residues():
        if rr.id[0]!=" ": continue
        for pa in res_atoms(rr):
            if any(np.linalg.norm(pa.get_coord()-x)<5.0 for x in lc):
                pset.add(rr.id[1]); break
    pocket=[]
    for rr in ch.get_residues():
        if rr.id[1] in pset and "CA" in rr:
            pocket.append((rr.id[1],rr["CA"].get_coord()))
    return pocket, dict(zip(ln,lc)), ch.id

ref_pocket, ref_lig, _ = pocket_and_ligand("4ZAU","YY3")
ref_res = [k for k,_ in ref_pocket]
align={}
for pdb,(lig,note) in ENTRIES.items():
    try:
        pocket, ligd, _ = pocket_and_ligand(pdb,lig)
        pm=dict(pocket)
        common=[k for k in ref_res if k in pm]
        x=np.array([dict(ref_pocket)[k] for k in common])
        y=np.array([pm[k] for k in common])
        sup=SVDSuperimposer(); sup.set(x,y); sup.run()
        rms_pocket=round(float(sup.get_rms()),3)
        # transform ligand of this structure onto ref frame
        rot,tran=sup.get_rotran()
        if lig=="YY3":
            common_atoms=sorted(set(ref_lig)&set(ligd))
            yl=np.array([ligd[a] for a in common_atoms]) @ rot + tran
            xl=np.array([ref_lig[a] for a in common_atoms])
            lig_rms=round(float(np.sqrt(((xl-yl)**2).sum(1).mean())),3)
        else:
            lig_rms=None
        align[pdb]={"pocket_residues_used":len(common),"pocket_CA_RMSD_to_4ZAU":rms_pocket,
                    "YY3_heavy_atom_RMSD_to_4ZAU":lig_rms}
    except Exception as e:
        align[pdb]={"error":str(e)}
results["_alignment_vs_4ZAU"]=align

json.dump(results, open("/app/analysis/out/structural_results.json","w"), indent=1)

# ---- human readable summary ----
lines=[]
for pdb,(lig,note) in ENTRIES.items():
    e=results[pdb]
    lines.append(f"\n=== {pdb} ({lig}) {note}")
    lines.append(f"seq_ref_seq_dif rows: {e['seq_dif']}")
    for ch,idmap in e["residue_identity"].items():
        muts=[]
        for pos,wt in WT_POS.items():
            obs=idmap.get(pos)
            if obs is None: continue
            muts.append(f"{wt}{pos}{obs}" + ("" if obs==wt else " <- MUTANT"))
        lines.append(f" chain {ch}: " + "; ".join(muts))
    for inst in e["ligand_instances"]:
        lines.append(f" ligand {lig} chain {inst['chain']} resseq {inst['resseq']}, res797={inst.get('res797')}, hook={inst.get('hook_atom')}, min dist={inst.get('min_hook_distance')}, covalent={inst.get('covalent_C_S_le2.1')}")
        lines.append(f"   nearest to hook: {inst.get('nearest_to_hook')}")
        if "C8_C9" in inst:
            lines.append(f"   warhead lengths C7=O {inst['C7_O_carbonyl']}, C7-C8 {inst['C7_C8']}, C8-C9 {inst['C8_C9']} (free ligand C=C ~1.34; saturated C-C ~1.50)")
        lines.append(f"   contacts<=4A: {', '.join(inst['contact_residues_4A'])}")
        lines.append(f"   polar<=3.5A: {', '.join(inst['polar_contacts_3.5A']) or 'none'}")
lines.append("\n=== ALIGNMENT vs 4ZAU (WT) ===")
for k,v in align.items(): lines.append(f"{k}: {v}")
open("/app/analysis/out/structural_summary.txt","w").write("\n".join(lines))
print("\n".join(lines))
