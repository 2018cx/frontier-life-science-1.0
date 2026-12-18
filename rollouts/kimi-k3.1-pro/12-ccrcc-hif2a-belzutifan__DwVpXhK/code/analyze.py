"""Reproduce the numeric and structural analyses used in proof/report.md."""
import csv
import json
import warnings
from pathlib import Path

import numpy as np
from Bio import Align
from Bio.PDB import PDBParser
from openpyxl import load_workbook
from scipy import stats

ROOT = Path(__file__).resolve().parent
WB = ROOT / "JCI201639.sdval.xlsx"


def summarize(writer, label, control, test, source):
    control = np.asarray(control, dtype=float)
    test = np.asarray(test, dtype=float)
    effect = test.mean() / control.mean()
    welch = stats.ttest_ind(test, control, equal_var=False)
    cv = test.var(ddof=1) / len(test)
    cc = control.var(ddof=1) / len(control)
    df = (cv + cc) ** 2 / (cv ** 2 / (len(test) - 1) + cc ** 2 / (len(control) - 1))
    rng = np.random.default_rng(20261216)
    bootstrap = []
    for _ in range(20000):
        c = rng.choice(control, len(control), replace=True).mean()
        t = rng.choice(test, len(test), replace=True).mean()
        bootstrap.append(t / c)
    writer.writerow({
        "contrast": label, "source": source,
        "control_values": ";".join(f"{x:.12g}" for x in control),
        "test_values": ";".join(f"{x:.12g}" for x in test),
        "control_mean": control.mean(), "test_mean": test.mean(),
        "difference": test.mean() - control.mean(), "percent_change": 100 * (effect - 1),
        "fold_change": effect, "welch_t": welch.statistic, "welch_df": df,
        "welch_p": welch.pvalue, "bootstrap_ratio_p025": np.quantile(bootstrap, 0.025),
        "bootstrap_ratio_p975": np.quantile(bootstrap, 0.975),
    })


def workbook_analysis():
    wb = load_workbook(WB, data_only=True)
    fields = ["contrast", "source", "control_values", "test_values", "control_mean",
              "test_mean", "difference", "percent_change", "fold_change", "welch_t",
              "welch_df", "welch_p", "bootstrap_ratio_p025", "bootstrap_ratio_p975"]
    with (ROOT / "workbook_effects.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        ws = wb["Figure 1"]
        groups = {"THOC2 sg1": 5, "THOC2 sg2": 8, "ALYREF sg1": 11, "ALYREF sg2": 14}
        for row in [3, 4, 5]:
            model = ws.cell(row, 1).value.strip()
            control = [ws.cell(row, col).value for col in range(2, 5)]
            for name, start in groups.items():
                test = [ws.cell(row, col).value for col in range(start, start + 3)]
                summarize(writer, f"{model}: {name} vs sgCtrl", control, test,
                          f"Figure 1J row {row}")
        for row in range(9, 13):
            perturbation = ws.cell(row, 1).value
            summarize(writer, f"786-O {perturbation}: HIF-2a WT vs EV",
                      [ws.cell(row, col).value for col in range(2, 5)],
                      [ws.cell(row, col).value for col in range(5, 8)],
                      f"Figure 1L row {row}")
        ws = wb["Figure 3"]
        for row in [3]:
            summarize(writer, "SOCS3 OE vs EV: HIF2a block C",
                      [ws.cell(row, col).value for col in range(2, 8)],
                      [ws.cell(row, col).value for col in range(8, 14)],
                      "Figure 3C row 3; cell identity not encoded in sheet")
        for row in [7]:
            summarize(writer, "SOCS3 OE vs EV: HIF2a block D",
                      [ws.cell(row, col).value for col in range(2, 8)],
                      [ws.cell(row, col).value for col in range(8, 14)],
                      "Figure 3D row 7; cell identity not encoded in sheet")
        for row in [11, 15, 19]:
            for label, start in [("SOCS3 vs EV", 5), ("SOCS3+GFP vs EV", 8),
                                 ("SOCS3+HIF2a vs SOCS3+GFP", 11)]:
                control = ([ws.cell(row, col).value for col in range(8, 11)]
                           if label == "SOCS3+HIF2a vs SOCS3+GFP" else
                           [ws.cell(row, col).value for col in range(2, 5)])
                summarize(writer, f"Figure 3 row {row}: {label}", control,
                          [ws.cell(row, col).value for col in range(start, start + 3)],
                          f"Figure 3 row {row}; cell/readout identity not encoded")
        ws = wb["FIgure 6"]
        for guide_start, guide_name in [(5, "sg3"), (8, "sg5"), (11, "sg8"), (14, "sg9")]:
            baseline = [ws.cell(11, col).value for col in range(2, 5)]
            control = [ws.cell(11, col).value for col in range(guide_start, guide_start + 3)]
            test = [ws.cell(12, col).value for col in range(guide_start, guide_start + 3)]
            summarize(writer, f"SOCS3+{guide_name}: HIF-2a vs GFP", control, test,
                      f"FIgure 6I {guide_name}; readout not encoded")
            summarize(writer, f"SOCS3+GFP {guide_name} vs SOCS3+GFP sgCtrl", baseline, control,
                      f"FIgure 6I {guide_name}; readout not encoded")
        ws = wb["Supplement Figure 3"]
        ev = [ws.cell(row, 4).value for row in range(7, 16)]
        so = [ws.cell(row, 11).value for row in range(7, 16)]
        summarize(writer, "Tumor-volume median W3-W11: SOCS3 OE vs EV", ev, so,
                  "Supplement Figure 3E D7:D14 vs K7:K14; unpaired summary only")
        ws = wb["Supplement Figure 4"]
        for row in [9, 10, 11]:
            model = ws.cell(row, 1).value.strip()
            for start, name in [(5, "2 uM"), (8, "5 uM")]:
                summarize(writer, f"{model}: Ruxo {name} vs DMSO",
                          [ws.cell(row, col).value for col in range(2, 5)],
                          [ws.cell(row, col).value for col in range(start, start + 3)],
                          f"Supplement Figure 4J row {row}")
    print((ROOT / "workbook_effects.csv").read_text())


def structure_analysis():
    warnings.filterwarnings("ignore", category=UserWarning)
    model = PDBParser(QUIET=True).get_structure("7W80", ROOT / "7W80.pdb")[0]
    ligand = model["B"][("H_72Q", 401, " ")]
    human = json.load(open(ROOT / "EPAS1_Q99814_uniprot.json"))["sequence"]["value"]
    mouse = json.load(open(ROOT / "EPAS1_P97481_uniprot.json"))["sequence"]["value"]
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    alignment = aligner.align(human, mouse)[0]
    mouse_to_human = {}
    for (hs, he), (ms, me) in zip(*alignment.aligned):
        for offset in range(he - hs):
            mouse_to_human[ms + offset + 1] = hs + offset + 1
    contact_rows = []
    with (ROOT / "structure_contacts.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["chain", "residue", "position", "human_position", "human_aa",
                         "min_heavy_atom_A", "atom_pairs_within_4A"])
        for chain in model:
            for residue in chain:
                if residue.id[0] != " ":
                    continue
                distances = [atom - lig_atom for atom in residue for lig_atom in ligand]
                minimum = min(distances)
                if minimum <= 6:
                    pos = residue.id[1]
                    mapped = mouse_to_human.get(pos) if chain.id == "B" else None
                    contact = [chain.id, residue.resname, pos, mapped,
                               human[mapped - 1] if mapped else None, minimum,
                               sum(float(d) <= 4 for d in distances)]
                    writer.writerow(contact)
                    contact_rows.append(contact)
    result = {
        "pdb": "7W80", "ligand": "72Q", "ligand_heavy_atoms": len(ligand),
        "ligand_occupancies": sorted(set(lig_atom.occupancy for lig_atom in ligand)),
        "human_EPAS1": "Q99814", "mouse_EPAS1": "P97481",
        "residue_identity_1_361": sum(human[i] == mouse[i] for i in range(361)) / 361,
        "residue_identity_PAS_B_239_350": sum(human[i - 1] == mouse[i - 1] for i in range(239, 351)) / 112,
        "all_contact_residues_le_4A_identical": all(row[2] == row[3] and row[1] != "UNK"
                                                    for row in contact_rows if row[5] <= 4),
        "contacts_le_4A": [row for row in contact_rows if row[5] <= 4],
    }
    (ROOT / "structure_summary.json").write_text(json.dumps(result, indent=2, default=float))
    print(json.dumps(result, indent=2, default=float))


if __name__ == "__main__":
    workbook_analysis()
    structure_analysis()
