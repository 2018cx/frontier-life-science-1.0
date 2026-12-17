from download import *

jobs = [
    (
        "bay.sdf",
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/BAY-1816032/SDF",
    ),
    ("BUB1.fasta", "https://rest.uniprot.org/uniprotkb/O43683.fasta"),
    (
        "bay.json",
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/BAY-1816032/property/SMILES,InChIKey,MolecularFormula/JSON",
    ),
    ("mapping.json", "https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/O43683"),
    ("CVQ.cif", "https://files.rcsb.org/ligands/download/CVQ.cif"),
    ("6f7b-sf.cif", "https://files.rcsb.org/download/6F7B-sf.cif"),
    ("6f7b.ccp4", "https://www.ebi.ac.uk/pdbe/coordinates/files/6f7b.ccp4"),
    ("6f7b_diff.ccp4", "https://www.ebi.ac.uk/pdbe/coordinates/files/6f7b_diff.ccp4"),
] + [
    (i + ".cif", "https://files.rcsb.org/download/" + i.upper() + ".cif")
    for i in ["6f7b", "4qpm", "4r8q", "5dmz"]
]
run(jobs)
