"""Unit tests on SYNTHETIC fixtures. These verify code correctness only; they are not evidence
about MYH7 or mavacamten. Run: python3 tests/test_core.py"""
import pathlib
import sys

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import structure  # noqa: E402
import stats  # noqa: E402
from variants import parse_protein_change, ref_consistency  # noqa: E402

FIX = pathlib.Path(__file__).parent / "fixtures"
checks = []


def check(name, cond, detail=""):
    checks.append((name, bool(cond), detail))
    print(f"{'PASS' if cond else 'FAIL'}  {name}  {detail}")


# --- protein change parsing -----------------------------------------------------------------
check("3-letter HGVS", parse_protein_change("p.(Arg403Gln)") == ("R", 403, "Q"))
check("1-letter field", parse_protein_change("R403Q") == ("R", 403, "Q"))
check("record title", parse_protein_change("NM_x(MYH7):c.1208G>A (p.Arg403Gln)") == ("R", 403, "Q"))
check("stop codon", parse_protein_change("p.Arg719Ter") == ("R", 719, "*"))
check("deletion not treated as missense", parse_protein_change("p.Arg403_Tyr404del") is None)
check("no match", parse_protein_change("MYH7, IVS15+1G>A") is None)

rc = ref_consistency([{"pos": 3, "ref": "C"}, {"pos": 3, "ref": "A"}, {"pos": 99, "ref": "A"}, {"pos": None, "ref": None}], "MACKQRSTVWN")
check("reference amino acid checked against sequence",
      [r["ref_matches_sequence"] for r in rc] == [True, False, None, None], str([r["ref_matches_sequence"] for r in rc]))

# --- alignment mapping ---------------------------------------------------------------------
TARGET = "MACKQRSTVWN"
ENTITY = "MACKQTVWN"
mapping, pid, n = structure.align_to_uniprot(ENTITY, TARGET)
got = [int(mapping[i]) for i in range(1, len(ENTITY) + 1)]
check("alignment maps entity residues to correct target positions",
      got == [1, 2, 3, 4, 5, 8, 9, 10, 11], f"mapping={got}")
check("alignment identity is 1.0 on identical residues", abs(pid - 1.0) < 1e-9 and n == 9, f"pid={pid} n={n}")

# --- contacts on synthetic mmCIF -----------------------------------------------------------
path = FIX / "synthetic.cif"
cif = MMCIF2Dict(path)
structure.cif_dict = lambda entry, _p=path: (MMCIF2Dict(_p), str(_p))
rows, xyz = structure.contacts("synthetic", "LIG", cutoff=4.0)
rows = structure.map_contacts(rows, cif, "1", TARGET, mapping)
chains = sorted((r["auth_seq_num"], r["resname"], r["uniprot_pos"], r["residue_consistent"]) for r in rows)
check("only the two residues within 4 A are reported",
      [r[0] for r in chains] == ["2", "9"] and len(rows) == 2, f"{chains}")
check("contact residues map to the correct UniProt positions", [r[2] for r in chains] == [2, 11], f"{chains}")
check("residue identities agree with target sequence", all(r[3] for r in chains), f"{chains}")

# --- statistics on hand-checkable inputs ----------------------------------------------------
pos = [1, 2, 3, 4, 11, 12]            # 6 positions, 4 inside 1-5
res = stats.domain_enrichment(pos, [(1, 5)], 11)          # p_expected = 5/11
check("binomial enrichment counts", res["inside"] == 4 and res["outside"] == 2, str(res))
from scipy import stats as sp  # noqa: E402
check("binomial p-value equals scipy direct calculation",
      abs(res["p_binomial_greater"] - sp.binomtest(4, 6, 5 / 11, alternative="greater").pvalue) < 1e-12,
      f"p={res['p_binomial_greater']:.4f}")
cmp = stats.compare_sets([1, 2, 3], [10, 11, 12, 9], [(1, 5)])
check("Fisher test perfectly separated sets", cmp["table_rows_A_B"] == [[3, 0], [0, 4]] and cmp["p_fisher"] < 0.05, str(cmp))
ov = stats.overlap_test([1, 2, 3], [2, 3, 8], list(range(1, 12)))
check("hypergeometric overlap", ov["overlap"] == 2 and ov["size_a_in_universe"] == 3 and ov["size_b_in_universe"] == 3
      and 0 <= ov["p_hypergeom_ge"] <= 1, str(ov))

# --- drug identity logic --------------------------------------------------------------------
mol = next(iter(Chem.SDMolSupplier(str(FIX / "ethanol.sdf"), removeHs=False)))
key = Chem.MolToInchiKey(mol)
check("InChIKey computed from an SDF matches InChIKey from the reference SMILES",
      key == Chem.MolToInchiKey(Chem.MolFromSmiles("CCO")) and len(key) == 27, key)

n_fail = sum(not c[1] for c in checks)
print(f"\n{len(checks) - n_fail}/{len(checks)} checks passed (synthetic fixtures only)")
sys.exit(1 if n_fail else 0)
