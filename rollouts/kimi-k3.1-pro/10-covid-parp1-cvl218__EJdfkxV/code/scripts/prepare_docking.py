import argparse
import json
from pathlib import Path

import gemmi
import numpy as np
from meeko import MoleculePreparation, PDBQTWriterLegacy
from openmm import NonbondedForce, unit
from openmm.app import NoCutoff, PDBFile
from openmm.app.forcefield import ForceField
from pdbfixer import PDBFixer
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors

RDLogger.DisableLog("rdApp.warning")
ROOT = Path(__file__).resolve().parents[2]


def prepare(output_directory):
    output = Path(output_directory).resolve()
    output.mkdir(parents=True, exist_ok=True)
    raw = ROOT / "data/raw"
    structure = gemmi.read_structure(str(raw / "4R6E.cif"))
    chain = structure[0]["A"]
    ligand = next(residue for residue in chain if residue.name == "3JD")
    coordinates = np.array([[atom.pos.x, atom.pos.y, atom.pos.z] for atom in ligand])
    center = coordinates.mean(axis=0)
    span = coordinates.max(axis=0) - coordinates.min(axis=0)
    (output / "pocket.json").write_text(json.dumps({"center": center.tolist(), "span": span.tolist()}, indent=2))

    clean = gemmi.Structure()
    clean.add_model(gemmi.Model("1"))
    protein_chain = gemmi.Chain("A")
    for residue in chain:
        if residue.het_flag == "A" and "CA" in residue:
            protein_chain.add_residue(residue)
    clean[0].add_chain(protein_chain)
    clean.setup_entities()
    clean.write_pdb(str(output / "receptor_A.pdb"))

    fixer = PDBFixer(filename=str(output / "receptor_A.pdb"))
    fixer.findMissingResidues()
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)
    fixed_path = output / "receptor_fixed.pdb"
    with fixed_path.open("w") as handle:
        PDBFile.writeFile(fixer.topology, fixer.positions, handle, keepIds=True)
    topology = PDBFile(str(fixed_path))

    forcefield = ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
    system = forcefield.createSystem(topology.topology, nonbondedMethod=NoCutoff, constraints=None, rigidWater=False)
    nonbonded = next(force for force in system.getForces() if isinstance(force, NonbondedForce))
    charges = [
        nonbonded.getParticleParameters(index)[0].value_in_unit(unit.elementary_charge)
        for index in range(system.getNumParticles())
    ]
    rdkit_protein = Chem.MolFromPDBFile(str(fixed_path), removeHs=False, sanitize=False)
    assert rdkit_protein is not None
    atom_types = {"C": "C", "H": "HD", "O": "OA", "N": "NA", "S": "SA"}
    lines = []
    for index, (atom, xyz, charge, rdkit_atom) in enumerate(zip(
        topology.topology.atoms(), topology.positions, charges, rdkit_protein.GetAtoms()
    ), start=1):
        assert atom.element.symbol == rdkit_atom.GetSymbol()
        atom_type = atom_types[atom.element.symbol]
        if atom_type == "C" and rdkit_atom.GetIsAromatic():
            atom_type = "A"
        lines.append(PDBQTWriterLegacy._make_pdbqt_line(
            index, atom.name, atom.residue.name, atom.residue.chain.id, int(atom.residue.id),
            xyz.value_in_unit(unit.angstrom), charge, atom_type,
        ))
    (output / "receptor.pdbqt").write_text("\n".join(lines) + "\nEND\n")
    print("RECEPTOR_ATOMS", len(lines), "NET_charge_rounded", round(sum(charges), 3), flush=True)

    ligand_inputs = {"reference_3JD": raw / "3JD_ideal.sdf", "CVL218": raw / "pubchem_71488522.sdf"}
    expected = {"reference_3JD": "C19H20N4O", "CVL218": "C17H15FN2O2"}
    for name, source in ligand_inputs.items():
        molecule = Chem.MolFromMolFile(str(source), removeHs=False)
        assert molecule is not None
        Chem.AssignStereochemistryFrom3D(molecule)
        molecule = Chem.AddHs(molecule, addCoords=True)
        setup = MoleculePreparation().prepare(molecule)
        assert len(setup) == 1
        pdbqt = PDBQTWriterLegacy.write_string(setup[0])
        if isinstance(pdbqt, tuple):
            pdbqt = pdbqt[0]
        (output / f"{name}.pdbqt").write_text(pdbqt)
        formula = rdMolDescriptors.CalcMolFormula(molecule)
        assert formula == expected[name], (name, formula)
        print("LIGAND", name, "formula", formula, "atoms", molecule.GetNumAtoms(),
              "canonical_smiles", Chem.MolToSmiles(molecule), flush=True)
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Prepare human PARP1 4R6E and two ligand PDBQT files")
    parser.add_argument("--output-dir", default=str(ROOT / "analysis/docking_prepared"))
    arguments = parser.parse_args()
    prepare(arguments.output_dir)
