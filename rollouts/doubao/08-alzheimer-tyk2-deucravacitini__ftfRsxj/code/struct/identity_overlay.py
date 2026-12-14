import gemmi, json
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from rdkit.Chem import rdMolDescriptors, rdMolAlign

LB7_SMILES="CNC(=O)c1c(cc(nn1)NC(=O)C2CC2)Nc3cccc(c3OC)c4ncn(n4)C"
DEUC_SMILES="[2H]C([2H])([2H])NC(=O)c1nnc(NC(=O)C2CC2)cc1Nc1cccc(-c2ncn(C)n2)c1OC"

# ---- identity from 2D descriptors ----
lb=Chem.MolFromSmiles(LB7_SMILES)
de=Chem.MolFromSmiles(DEUC_SMILES)
# strip isotope labels (D -> implicit H) and remove explicit Hs
for a in de.GetAtoms(): a.SetIsotope(0)
de_noiso=Chem.RemoveHs(de)
lb_can=Chem.MolToSmiles(lb); de_can=Chem.MolToSmiles(de_noiso)
ik_lb=Chem.MolToInchiKey(lb); ik_de=Chem.MolToInchiKey(de); ik_de_ni=Chem.MolToInchiKey(de_noiso)
print("LB7  canonical:", lb_can)
print("deuc canonical (D stripped):", de_can)
print("identical canonical SMILES:", lb_can==de_can)
print("LB7 formula:", rdMolDescriptors.CalcMolFormula(lb),
      "| deuc formula:", rdMolDescriptors.CalcMolFormula(de),
      "| deuc no-isotope:", rdMolDescriptors.CalcMolFormula(de_noiso))
print("InChIKey LB7:", ik_lb)
print("InChIKey deuc:", ik_de)
print("  main block equal:", ik_lb.split('-')[0]==ik_de.split('-')[0],
      "| stereo block equal:", ik_lb.split('-')[1]==ik_de.split('-')[1],
      "| isotope block deuc:", ik_de.split('-')[2])
print("heavy atoms:", lb.GetNumHeavyAtoms(), de_noiso.GetNumHeavyAtoms())

# ---- build raw LB7 3D mol from 6NZP crystal (chain B) ----
st=gemmi.read_structure("/app/analysis/struct/pdb/6NZP.cif")
lig_res=None
for ch in st[0]:
    if ch.name=="B":
        for r in ch:
            if r.name=="LB7": lig_res=r
atoms=[a for a in lig_res if a.element!=gemmi.Element("H")]
# write minimal V2000 mol block
lines=["LB7crystal","  RDKit? no, manual",""]
lines.append(f"{len(atoms):3d}{0:3d}  0  0  0  0            999 V2000")
for a in atoms:
    lines.append(f"{a.pos.x:10.4f}{a.pos.y:10.4f}{a.pos.z:10.4f} {a.element.name:>3}  0  0  0  0  0  0  0  0  0  0  0  0")
# need bonds: pull from CCD cif _chem_comp_bond
import re
ccd=open("/app/analysis/struct/LB7.cif").read()
bonds=re.findall(r"^LB7\s+(\S+)\s+(\S+)\s+(SING|DOUB|TRIP)\b", ccd, re.M)
order={"SING":1,"DOUB":2,"TRIP":3}
lines[3]=f"{len(atoms):3d}{len(bonds):3d}  0  0  0  0            999 V2000"
idx={a.name:i+1 for i,a in enumerate(atoms)}
incl=[(n1,n2,bo) for n1,n2,bo in bonds if n1 in idx and n2 in idx]
lines[3]=f"{len(atoms):3d}{len(incl):3d}  0  0  0  0            999 V2000"
for n1,n2,bo in incl:
    lines.append(f"{idx[n1]:3d}{idx[n2]:3d}{order[bo]:3d}  0  0  0  0")
lines += ["M  END","$$$$"]
raw=Chem.MolFromMolBlock("\n".join(lines), removeHs=False)
print("\nraw crystal mol atoms:", raw.GetNumHeavyAtoms(), "bonds:", raw.GetNumBonds())
crystal=AllChem.AssignBondOrdersFromTemplate(lb, raw)
print("bond-order assignment OK; conformers:", crystal.GetNumConformers())

# ---- embed deucravacitinib (non-deuterated) and align to crystal ----
de3d_h=Chem.AddHs(Chem.Mol(de_noiso))
nconf=AllChem.EmbedMultipleConfs(de3d_h, numConfs=40, randomSeed=7,
        pruneRmsThresh=0.25, maxAttempts=2000)
AllChem.MMFFOptimizeMoleculeConfs(de3d_h, maxIters=500)
de3d=Chem.RemoveHs(de3d_h)  # heavy-only, keeps conformer coords
match=crystal.GetSubstructMatch(de3d)  # map de3d atom i -> crystal atom match[i]
assert len(match)==de3d.GetNumAtoms(), (len(match), de3d.GetNumAtoms())
amap=[(i, match[i]) for i in range(de3d.GetNumAtoms())]
rmsds=[AllChem.AlignMol(de3d, crystal, c, -1, amap) for c in range(de3d.GetNumConformers())]
hrms=[]
for c in range(de3d.GetNumConformers()):
    d=[]
    for di,ci in amap:
        p1=de3d.GetConformer(c).GetAtomPosition(di); p2=crystal.GetConformer().GetAtomPosition(ci)
        d.append(p1.Distance(p2))
    hrms.append((sum(x*x for x in d)/len(d))**0.5)
out={"canonical_smiles_identical": lb_can==de_can,
     "LB7_formula": rdMolDescriptors.CalcMolFormula(lb),
     "deucravacitinib_formula": rdMolDescriptors.CalcMolFormula(de),
     "inchikey_LB7": ik_lb, "inchikey_deucravacitinib": ik_de,
     "main_block_equal": ik_lb.split('-')[0]==ik_de.split('-')[0],
     "stereo_block_equal": ik_lb.split('-')[1]==ik_de.split('-')[1],
     "best_heavy_atom_RMSD_A": round(min(hrms),3),
     "best_all_atom_RMSD_A": round(min(rmsds),3),
     "n_conformers": int(de3d.GetNumConformers())}
json.dump(out, open("/app/analysis/results/chemical_identity_overlay.json","w"), indent=1)
print(json.dumps(out, indent=1))
Chem.MolToMolFile(crystal, "/app/analysis/struct/LB7_crystal_3d.mol")
