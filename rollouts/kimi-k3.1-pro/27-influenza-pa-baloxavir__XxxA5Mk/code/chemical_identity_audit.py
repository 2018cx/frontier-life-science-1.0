#!/usr/bin/env python3
"""Retrieve and audit the two PubChem SDF records used in this limited study."""

import argparse
import csv
import hashlib
import json
import subprocess
import tempfile
from collections import Counter
from pathlib import Path
from urllib.parse import quote

from rdkit import Chem, __version__ as rdkit_version
from rdkit.Chem import rdMolDescriptors


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
TABLES = ROOT / "analysis" / "tables"
RECORDS = {
    "baloxavir_marboxil": "124081896",
    "baloxavir_acid": "124081876",
}


def retrieve(name, refresh=False):
    """The endpoint is selected by name, then checked against the retrieved CID."""
    RAW.mkdir(parents=True, exist_ok=True)
    path = RAW / f"{name}.sdf"
    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
        f"{quote(name.replace('_', ' '), safe='')}/SDF"
    )
    if not refresh and path.is_file():
        return path, url
    with tempfile.NamedTemporaryFile(dir=RAW, prefix=name, suffix=".tmp", delete=False) as handle:
        temporary = Path(handle.name)
    try:
        result = subprocess.run(
            ["curl", "--fail", "--silent", "--show-error", "--location",
             "--retry", "2", "--max-time", "60", url, "--output", str(temporary)],
            check=False,
        )
        if result.returncode == 0:
            temporary.replace(path)
        elif not path.is_file():
            raise RuntimeError(f"Retrieval failed and no saved input exists: {name}")
        else:
            print("Retrieval failed; using the already saved raw record:", name)
    finally:
        temporary.unlink(missing_ok=True)
    return path, url


def read_one_record(path):
    raw = path.read_bytes()
    if raw.count(b"$$$$") != 1 or not raw.endswith(b"$$$$\n"):
        raise ValueError(f"Expected exactly one complete SDF record: {path}")
    parsed = list(Chem.SDMolSupplier(str(path), removeHs=False, sanitize=True))
    if len(parsed) != 1 or parsed[0] is None:
        raise ValueError(f"SDF did not yield one sanitizable molecule: {path}")
    record = parsed[0]
    molecule = Chem.RemoveHs(record)
    cid = record.GetProp("PUBCHEM_COMPOUND_CID")
    if path.read_text().partition("\n")[0] != cid or cid != RECORDS[path.stem]:
        raise ValueError(f"Unexpected or inconsistent CID in {path}")
    return raw, record, molecule, cid


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--retrieve", action="store_true",
        help="Fetch PubChem name-resolved SDFs before analysis; replace the cached raw files",
    )
    args = parser.parse_args()
    rows = []
    molecules = {}
    source_rows = []
    for name in RECORDS:
        path, url = retrieve(name, refresh=args.retrieve)
        raw, record, molecule, cid = read_one_record(path)
        molecules[name] = molecule
        formula = rdMolDescriptors.CalcMolFormula(molecule)
        centers = Chem.FindMolChiralCenters(
            molecule, includeUnassigned=True, useLegacyImplementation=False
        )
        if formula != record.GetProp("PUBCHEM_MOLECULAR_FORMULA"):
            raise ValueError("Formula independently calculated from SDF differs from its field")
        if record.GetProp("PUBCHEM_COORDINATE_TYPE").splitlines()[0] != "1":
            raise ValueError("Expected 2D coordinates")
        if Chem.MolToInchiKey(molecule) != record.GetProp("PUBCHEM_IUPAC_INCHIKEY"):
            raise ValueError("Structure-derived InChIKey differs from the SDF field")
        if len(centers) != 2 or [center[1] for center in centers] != ["R", "S"]:
            raise ValueError("Expected two assigned R/S stereocentres")
        rows.append({
            "record": name,
            "cid": cid,
            "single_sdf_records": 1,
            "molecular_formula": formula,
            "monoisotopic_mass_from_sdf": record.GetProp("PUBCHEM_EXACT_MASS"),
            "inchikey": Chem.MolToInchiKey(molecule),
            "isomeric_smiles": Chem.MolToSmiles(molecule),
            "heavy_atom_count_sdf": record.GetNumHeavyAtoms(),
            "heavy_atom_count_independent": molecule.GetNumHeavyAtoms(),
            "formal_charge": Chem.GetFormalCharge(molecule),
            "component_count": len(Chem.GetMolFrags(molecule)),
            "neutral_single_component": (
                Chem.GetFormalCharge(molecule) == 0
                and len(Chem.GetMolFrags(molecule)) == 1
                and int(record.GetProp("PUBCHEM_TOTAL_CHARGE")) == 0
                and int(record.GetProp("PUBCHEM_COMPONENT_COUNT")) == 1
            ),
            "assigned_R_S_centres": ";".join(label for _, label in centers),
            "undefined_stereocentres": sum(label == "?" for _, label in centers),
            "explicit_hydrogen_count_sdf": record.GetNumAtoms() - record.GetNumHeavyAtoms(),
            "coordinate_type": "2D",
            "conformer_is_3d": record.GetConformer().Is3D(),
            "raw_sha256": hashlib.sha256(raw).hexdigest(),
            "raw_bytes": len(raw),
            "source_url": url,
        })
        source_rows.append({
            "cid": cid,
            "iupac_name": record.GetProp("PUBCHEM_IUPAC_NAME"),
            "inchi": record.GetProp("PUBCHEM_IUPAC_INCHI"),
            "coordinate_type_raw": record.GetProp("PUBCHEM_COORDINATE_TYPE").replace("\n", ";"),
        })

    marboxil = molecules["baloxavir_marboxil"]
    acid = molecules["baloxavir_acid"]
    mapped = marboxil.GetSubstructMatch(acid, useChirality=True)
    if not mapped or len(mapped) != acid.GetNumAtoms():
        raise ValueError("Acid's full heavy-atom/stereochemical graph is not embedded in marboxil")

    marboxil_elements = Counter(atom.GetSymbol() for atom in marboxil.GetAtoms())
    acid_elements = Counter(atom.GetSymbol() for atom in acid.GetAtoms())
    extra_heavy = dict(marboxil_elements - acid_elements)
    h_difference = rows[0]["explicit_hydrogen_count_sdf"] - rows[1]["explicit_hydrogen_count_sdf"]
    mass_difference = (
        rdMolDescriptors.CalcExactMolWt(marboxil)
        - rdMolDescriptors.CalcExactMolWt(acid)
    )
    if extra_heavy != {"C": 3, "O": 3} or h_difference != 4:
        raise ValueError("Unexpected formula difference")

    acid_oxygen = next(
        atom for atom in acid.GetAtoms()
        if atom.GetAtomicNum() == 8 and atom.GetDegree() == 1
        and atom.GetTotalNumHs() == 1
    )
    shared_oxygen = marboxil.GetAtomWithIdx(mapped[acid_oxygen.GetIdx()])
    carbonate_carbons = [
        neighbor.GetIdx() for neighbor in shared_oxygen.GetNeighbors()
        if neighbor.GetIdx() not in mapped
    ]
    unmapped_bonds = []
    for bond in marboxil.GetBonds():
        ends = {bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()}
        if ends - set(mapped) and ends & set(mapped):
            unmapped_bonds.append(tuple(sorted(ends)))
    carbonate_connection = (
        len(carbonate_carbons) == 1
        and marboxil.GetAtomWithIdx(carbonate_carbons[0]).GetAtomicNum() == 6
        and len(unmapped_bonds) == 1
    )
    if not carbonate_connection:
        raise ValueError("The marboxil substituent is not attached at the acid's hydroxy oxygen")
    extra_heavy_indices = sorted(set(range(marboxil.GetNumAtoms())) - set(mapped))
    carbonate_query = Chem.MolFromSmarts(
        "[O:1]-[CH2:2]-[O:3]-[C:4](=[O:5])-[O:6]-[CH3:7]"
    )
    carbonate_matches = marboxil.GetSubstructMatches(carbonate_query)
    if not (
        len(carbonate_matches) == 1
        and carbonate_matches[0][0] == shared_oxygen.GetIdx()
        and set(carbonate_matches[0][1:]) == set(extra_heavy_indices)
    ):
        raise ValueError("Carboxymethyl methyl-carbonate graph was not verified")

    TABLES.mkdir(parents=True, exist_ok=True)
    with (TABLES / "chemical_identity.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    with (TABLES / "source_fields.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(source_rows[0]))
        writer.writeheader()
        writer.writerows(source_rows)

    result = {
        "marboxil_minus_acid": {
            "heavy_elements": extra_heavy,
            "hydrogens": h_difference,
            "implied_formula": "C3H4O3",
            "monoisotopic_mass_da": round(mass_difference, 8),
            "mass_da_rounded": round(mass_difference),
            "heavy_atom_graph_acid_in_marboxil": True,
            "stereocentres_preserved_in_embedded_graph": True,
            "extra_atom_indices_zero_based": extra_heavy_indices,
            "bonds_between_shared_and_extra_atoms_zero_based": unmapped_bonds,
            "formula_comment": (
                "C3H4O3 is a neutral replacing-group difference, not an isolated "
                "fragment, because the substituent replaces one H."
            ),
            "substituent_interpretation": "COC(=O)OCO- (a methyl carbonate substituent)",
        },
        "rdkit_version": rdkit_version,
        "records": rows,
    }
    (TABLES / "analysis_summary.json").write_text(json.dumps(result, indent=2) + "\n")
    for row in rows:
        print(row["record"], row["cid"], row["molecular_formula"], row["inchikey"])
        print("  raw sha256:", row["raw_sha256"])
    print("Marboxil minus acid:", result["marboxil_minus_acid"]["implied_formula"])
    print("Mass difference:", round(mass_difference), "Da (unrounded:", mass_difference, ")")
    print("Acid heavy-atom graph embedded with stereochemistry:", bool(mapped))
    print("Substituent connected at acid hydroxy oxygen:", carbonate_connection)
    print("Raw, field-level outputs written to", TABLES)


if __name__ == "__main__":
    main()
