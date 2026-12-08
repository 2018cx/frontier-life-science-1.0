"""Extract task measurements from pinned public source files (maintainer use)."""

import argparse
import csv
import hashlib
from pathlib import Path

from Bio.PDB.mmcifio import MMCIFIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from openpyxl import load_workbook

SOURCES = {
    "jci.insight.148841.sdd1.xlsx": "081dfa76f0bfa4a24516b5d0816095684fe2c5c2a4a89118f3b808b97bdcd666",
    "6O2P.cif": "4c673f85f791e2dafa360fd86290fa863cf31afa3b8c98220c230dc0a379dd19",
    "6MSM.cif": "d387fdca7bf379793faa0b7abd0a138e813fdeb078a7227a1299ee1175bd29dd",
}


def write_csv(folder, name, header, rows):
    with (folder / name).open("w", newline="", encoding="utf-8") as stream:
        csv.writer(stream, lineterminator="\n").writerows([header, *rows])


def extract_measurements(workbook, output):
    fig2 = workbook["Source Data for Figure 2"]
    records = [
        (group, number, fig2.cell(row, col).value)
        for col, group, n in [(2, "F312del/F508del", 3), (4, "F508del/WT", 3), (6, "WT/WT", 12)]
        for number, row in enumerate(range(7, 7 + n), 1)
    ]
    write_csv(output, "airway_transport.csv", ["genotype", "sample", "delta_isc_ua"], records)

    fig4 = workbook["Source Data for Figure 4"]
    records = [
        (group, endpoint, i, fig4.cell(row, i + 1).value)
        for endpoint, first, counts in [
            ("amplitude_pa", 6, (8, 8)), ("open_probability", 15, (8, 8)),
        ]
        for group, row, n in zip(("WT", "F312del"), (first, first + 1), counts)
        for i in range(1, n + 1)
    ]
    write_csv(output, "baseline_patches.csv", ["construct", "endpoint", "observation", "value"], records)

    fig5 = workbook["Source Data for Figure 5"]
    records = [
        ("F312del", endpoint, concentration, i, fig5.cell(first + offset, i + 1).value)
        for endpoint, first in [("amplitude_pa", 6), ("open_probability", 18)]
        for offset, (concentration, n) in enumerate(zip((0, 10, 100, 1000, 10000), (8, 5, 8, 6, 3)))
        for i in range(1, n + 1)
    ]
    write_csv(output, "ivacaftor_patches.csv",
              ["construct", "endpoint", "ivacaftor_nm", "observation", "value"], records)

    fig6 = workbook["Source Data for Figure 6B"]
    groups = [("F312del", 1, 57, 12), ("F312del", 2, 70, 4),
              ("F508del", 1, 75, 3), ("F508del", 2, 79, 4), ("WT", 1, 84, 4)]
    transport = [(variant, clone, i, fig6.cell(first + i - 1, 3).value)
                 for variant, clone, first, n in groups for i in range(1, n + 1)]
    write_csv(output, "clonal_transport.csv", ["construct", "clone", "replicate", "delta_isc_ua_cm2"], transport)
    expression = [(variant, clone, fig6.cell(first, 5).value) for variant, clone, first, _ in groups[:-1]]
    write_csv(output, "clonal_expression.csv", ["construct", "clone", "cftr_to_hprt1_mean"], expression)


def extract_structure(source, output):
    data = MMCIF2Dict(str(source))
    # Keep the deposited coordinates and sequence mapping, not citations or annotations.
    keep = ("_atom_site.", "_entry.", "_entity_poly.", "_pdbx_poly_seq_scheme.", "_struct_ref_seq_dif.")
    io = MMCIFIO()
    io.set_dict({key: val for key, val in data.items() if key == "data_" or key.startswith(keep)})
    with output.open("w", encoding="ascii", newline="\n") as stream:
        io.save(stream)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    for name, expected in SOURCES.items():
        if hashlib.sha256((args.sources / name).read_bytes()).hexdigest() != expected:
            raise SystemExit(f"source checksum mismatch: {name}")
    args.out.mkdir(parents=True, exist_ok=True)
    workbook = load_workbook(args.sources / "jci.insight.148841.sdd1.xlsx", read_only=False, data_only=True)
    extract_measurements(workbook, args.out)
    workbook.close()
    for entry in ("6O2P.cif", "6MSM.cif"):
        extract_structure(args.sources / entry, args.out / entry)
    with (args.out / "SHA256SUMS").open("w", encoding="ascii", newline="\n") as stream:
        for path in sorted([*args.out.glob("*.csv"), *args.out.glob("*.cif")]):
            stream.write(f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.name}\n")


if __name__ == "__main__":
    main()
