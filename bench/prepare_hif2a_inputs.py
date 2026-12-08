"""Extract the pinned public measurement and coordinate inputs for task 12.

Measurement sources (CC BY 4.0; extracts retain the reported observations):
  Fang et al., J Clin Invest 136(10), e201639. https://doi.org/10.1172/JCI201639
  fang-source.xlsx: https://www.jci.org/articles/view/201639/sd/4
  Madsen et al., J Clin Invest 136(23), e204613. https://doi.org/10.1172/JCI204613
  madsen-source.xlsx: https://www.jci.org/articles/view/204613/sd/8

Structural sources (wwPDB CC0 1.0; file metadata removed as described below):
  https://files.rcsb.org/download/7W80.cif and https://files.rcsb.org/download/3F1O.cif
"""

import argparse
import csv
import hashlib
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.mmcifio import MMCIFIO
from openpyxl import load_workbook


SOURCES = {
    "fang-source.xlsx": "97d9f90e4c5ff84db624bd33488015aeda95b88afd45776580ae358731333e4b",
    "madsen-source.xlsx": "c70388b8b782c9cf6f53d76a98156c15d906e5c21dba901ac42b8e4d02a4cee9",
    "7W80.cif": "8d4f4943bf539639537c1336f778f3883af516f33d7d7112cfc3c22702ba7987",
    "3F1O.cif": "c2ae0b902e68c4d1d18ebcb04664355ef8ca613db75b0453523e08d2ef21a443",
}


def write_csv(out, name, header, rows):
    with (out / name).open("w", newline="", encoding="ascii") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def values(sheet, row, column, count):
    for index in range(count):
        value = sheet.cell(row, column + index).value
        if value is not None:
            if type(value) not in (int, float):
                raise ValueError(f"unexpected value: {sheet.title}, {row}, {column + index}")
            yield index + 1, value


def extract(fang, madsen, out):
    s = fang["Figure 3"]
    lines = ["786-O", "A498", "UMRC2"]
    treatments = ["empty_vector", "SOCS3", "SOCS3+GFP", "SOCS3+HIF2A"]
    write_csv(out, "colony_growth.csv", ("cell_line", "condition", "observation", "relative_growth"), (
        (line, condition, index, value)
        for line, row in zip(lines, (11, 15, 19))
        for condition, col in zip(treatments, (2, 5, 8, 11))
        for index, value in values(s, row, col, 3)
    ))
    write_csv(out, "socs3_expression.csv", ("cell_line", "condition", "observation", "relative_EPAS1"), (
        (line, condition, index, value)
        for line, row in zip(lines[:2], (3, 7))
        for condition, col in zip(treatments[:2], (2, 8))
        for index, value in values(s, row, col, 6)
    ))

    s = madsen["Fig S2B"]
    genes = ["HIF1A", "EPAS1", "NDRG1", "SLC2A1", "VEGFA", "CCND1", "PGK1"]
    drugs = ["vehicle", "belzutifan", "PT2399"]
    oxygen = ["normoxia", "hypoxia"]
    header = ("oxygen", "treatment", "gene", "observation", "relative_expression")
    write_csv(out, "tumor_drug_qpcr.csv", header, (
        (condition, drug, gene, index, value)
        for oi, condition in enumerate(oxygen)
        for di, drug in enumerate(drugs)
        for gi, gene in enumerate(genes)
        for index, value in values(s, 2 + 3 * oi + di, 2 + 3 * gi, 3)
    ))

    s = madsen["Fig S2C"]
    genes = ["HIF1A", "EPAS1", "SLC2A1", "NDRG1", "VEGFA", "CCND1", "PGK1"]
    write_csv(out, "tcell_drug_qpcr.csv", header, (
        (condition, drug, gene, index, value)
        for gi, gene in enumerate(genes)
        for di, drug in enumerate(drugs)
        for oi, condition in enumerate(oxygen)
        for index, value in values(s, 2 + 4 * gi + di, 3 + 4 * oi, 4)
    ))


def strip_mmcif(source, destination):
    data = MMCIF2Dict(str(source))
    keep = ("_atom_site.", "_entry.", "_entity_poly.", "_pdbx_poly_seq_scheme.", "_struct_ref.",
            "_struct_ref_seq.", "_struct_ref_seq_dif.")
    tags = {"_entity_src_gen.entity_id", "_entity_src_gen.pdbx_gene_src_scientific_name",
            "_entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id", "_entity.id", "_entity.pdbx_mutation"}
    io = MMCIFIO()
    io.set_dict({key: val for key, val in data.items() if key == "data_" or key in tags or key.startswith(keep)})
    with destination.open("w", encoding="ascii", newline="\n") as stream:
        io.save(stream)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    for filename, digest in SOURCES.items():
        if hashlib.sha256((args.sources / filename).read_bytes()).hexdigest() != digest:
            raise SystemExit(f"source checksum mismatch: {filename}")
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    books = [load_workbook(args.sources / name, read_only=False, data_only=True)
             for name in ("fang-source.xlsx", "madsen-source.xlsx")]
    try:
        extract(*books, out)
    finally:
        for book in books:
            book.close()
    for filename in ("7W80.cif", "3F1O.cif"):
        strip_mmcif(args.sources / filename, out / filename)
    files = sorted(list(out.glob("*.csv")) + list(out.glob("*.cif")))
    with (out / "SHA256SUMS").open("w", encoding="ascii", newline="\n") as stream:
        for path in files:
            stream.write(f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.name}\n")


if __name__ == "__main__":
    main()
