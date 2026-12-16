"""Prepare receptors (PDBQT written by hand: AutoDock atom typing + polar hydrogens only)
and ligands (RDKit embedding -> Meeko PDBQT). Crystal ligands are kept as references."""
import json, os, sys
import numpy as np
import requests
from Bio.PDB import PDBParser, PDBIO, Select
from pdbfixer import PDBFixer
from openmm.app import Modeller, ForceField, PDBFile
from rdkit import Chem
from rdkit.Chem import AllChem

RAW = "/app/data/raw/structures"
OUT = "/app/data/prepared"
os.makedirs(OUT + "/receptors", exist_ok=True)
os.makedirs(OUT + "/ligands", exist_ok=True)

RECEPTORS = {
    "PARP1_7AAA_apo":         dict(pdb="7AAA", chain="A", lig=None),
    "PARP1_7AAC_veliparib":   dict(pdb="7AAC", chain="A", lig="78P"),
    "PARP1_7KK4_olaparib":    dict(pdb="7KK4", chain="A", lig="09L"),
    "PARP1_7KK3_talazoparib": dict(pdb="7KK3", chain="A", lig="2YQ"),
    "PARP1_6VKK_rucaparib":   dict(pdb="6VKK", chain="A", lig="RPB"),
    "PARP1_6BHV_BAD":         dict(pdb="6BHV", chain="A", lig="DQV"),
    "PARP2_4ZZY_D7N":         dict(pdb="4ZZY", chain="A", lig="D7N"),
}
AROM = {  # residue -> aromatic ring heavy atoms
    "PHE": {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"}, "TYR": {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "TRP": {"CG", "CD1", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "HIS": {"CG", "ND1", "CD2", "CE1", "NE2"},
}

def write_pdbqt(pdb_path, pdbqt_path):
    """Protein PDB (with all H) -> PDBQT. Non-polar hydrogens are dropped (united atom)."""
    st = PDBParser(QUIET=True).get_structure("r", pdb_path)[0]
    heavy = [a for a in st.get_atoms() if a.element != "H"]
    hyd = [a for a in st.get_atoms() if a.element == "H"]
    lines, serial = [], 0
    for a in heavy:
        res = a.get_parent(); rn = res.resname.strip(); name = a.get_name().strip()
        el = a.element
        attached_h = [h for h in hyd if np.linalg.norm(h.coord - a.coord) < 1.3]
        if el == "C":
            t = "A" if rn in AROM and name in AROM[rn] else "C"
        elif el == "N":
            t = "N" if (rn == "HIS" and name in ("ND1", "NE2") and not attached_h) else "NA"
        elif el == "O":
            t = "OA"
        elif el == "S":
            t = "SA" if (rn == "CYS" and name == "SG") else "S"
        else:
            continue
        if t in ("NA", "OA", "SA"):
            for h in attached_h:
                serial += 1
                lines.append(f"HETATM{serial:5d} {(' H' + t[-1]):>4} {rn:>3} {res.parent.id}{res.id[1]:4d}    "
                             f"{h.coord[0]:8.3f}{h.coord[1]:8.3f}{h.coord[2]:8.3f}  1.00  0.00     0.000 HD ")
        serial += 1
        lines.append(f"ATOM  {serial:5d} {name:>4} {rn:>3} {res.parent.id}{res.id[1]:4d}    "
                     f"{a.coord[0]:8.3f}{a.coord[1]:8.3f}{a.coord[2]:8.3f}  1.00  0.00     0.000 {t:2s} ")
    open(pdbqt_path, "w").write("\n".join(lines) + "\n")

class ChainSelect(Select):
    def __init__(self, chain): self.chain = chain
    def accept_chain(self, chain): return chain.id == self.chain
    def accept_residue(self, res): return res.id[0] == " "

def prepare_receptor(name, spec):
    st = PDBParser(QUIET=True).get_structure(spec["pdb"], f"{RAW}/{spec['pdb']}.pdb")
    io = PDBIO(); io.set_structure(st)
    prot = f"{OUT}/receptors/{name}_protein.pdb"
    io.save(prot, ChainSelect(spec["chain"]))
    fixer = PDBFixer(filename=prot)
    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingResidues(); fixer.missingResidues = {}   # keep the crystallographic construct
    fixer.findNonstandardResidues(); fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms(); fixer.addMissingAtoms()
    modeller = Modeller(fixer.topology, fixer.positions)
    modeller.addHydrogens(ForceField("amber14-all.xml", "amber14/tip3p.xml"), pH=7.4)
    pdb_h = f"{OUT}/receptors/{name}.pdb"
    PDBFile.writeFile(modeller.topology, modeller.positions, open(pdb_h, "w"), keepIds=True)
    write_pdbqt(pdb_h, f"{OUT}/receptors/{name}.pdbqt")
    if spec["lig"]:
        lines = [l for l in open(f"{RAW}/{spec['pdb']}.pdb")
                 if l.startswith("HETATM") and l[17:20].strip() == spec["lig"] and l[21] == spec["chain"]
                 and l[16] in (" ", "A")]
        open(f"{OUT}/ligands/{name}_crystal.pdb", "w").write("".join(lines))
    n = sum(1 for _ in open(f"{OUT}/receptors/{name}.pdbqt"))
    print(name, "receptor pdbqt atoms:", n, flush=True)

def prepare_ligand(tag, smiles, n_conf=50):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    ps = AllChem.ETKDGv3(); ps.randomSeed = 0xF00D; ps.numConfs = n_conf; ps.pruneRmsThresh = 0.2
    cids = list(AllChem.EmbedMultipleConfs(m, ps.numConfs, ps))
    res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=5000)
    energies = sorted([(e, cid) for (conv, e), cid in zip(res, cids)])
    best = energies[0][1]
    out = Chem.Mol(m)
    out.RemoveAllConformers(); out.AddConformer(Chem.Conformer(m.GetConformer(best)), assignId=True)
    w = Chem.SDWriter(f"{OUT}/ligands/{tag}.sdf"); w.write(out); w.close()
    print(tag, "confs", len(cids), "Emin(kcal)", round(energies[0][0], 2), flush=True)

if __name__ == "__main__":
    for name, spec in RECEPTORS.items():
        prepare_receptor(name, spec)
    # CVL218 from its PubChem identity record; inhibitors from the wwPDB chemical-component
    # dictionary of the very structures used (no activity data consulted)
    lig = {"CVL218": Chem.MolToSmiles(Chem.MolFromMolFile("/app/data/raw/pubchem/cvl218_2d.sdf"))}
    for tag, cc in [("veliparib", "78P"), ("olaparib", "09L"), ("talazoparib", "2YQ"),
                    ("rucaparib", "RPB"), ("BAD", "DQV"), ("PARP2_lig_D7N", "D7N")]:
        d = json.load(open(f"{RAW}/chemcomp_{cc}.json"))
        desc = d["rcsb_chem_comp_descriptor"]
        if isinstance(desc, dict):
            desc = [desc]
        lig[tag] = [x["SMILES"] for x in desc if "SMILES" in x and x.get("type", "SMILES") == "SMILES"][0]
    # decoys: drugs with no known PARP activity and MW near CVL218 (298 Da); PubChem identity records
    decoys = ["fluconazole", "diclofenac", "celecoxib", "losartan", "metoprolol", "propranolol",
              "atomoxetine", "flibanserin", "cinacalcet", "sildenafil", "dapsone", "chloroquine",
              "hydroxychloroquine", "molnupiravir", "oseltamivir", "sitagliptin", "buspirone",
              "tadalafil", "clonazepam", "loratadine", "glyburide", "ketoconazole", "miconazole",
              "nitrendipine", "nimodipine"]
    decoy_info = {}
    for dname in decoys:
        base = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/" + requests.utils.quote(dname)
        r = requests.get(base + "/cids/JSON", timeout=30).json()
        cid = r["IdentifierList"]["CID"][0]
        p = requests.get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/SMILES,MolecularWeight/JSON", timeout=30).json()["PropertyTable"]["Properties"][0]
        lig["decoy_" + dname] = p["SMILES"]
        decoy_info[dname] = p
        print("decoy", dname, cid, p["MolecularWeight"], flush=True)
    json.dump(decoy_info, open(f"{OUT}/ligands/decoy_info.json", "w"), indent=1)
    json.dump(lig, open(f"{OUT}/ligands/ligand_smiles.json", "w"), indent=1)
    for tag, smi in lig.items():
        prepare_ligand(tag, smi)
