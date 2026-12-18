#!/usr/bin/env python3
"""Recompute the quantitative claims in /app/proof/report.md from local raw files."""
import csv, gzip, json, math
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser, MMCIFParser
from scipy.stats import chi2

ROOT = Path("/app/analysis")

def gtex_medians():
    path = ROOT/"data"/"GTEx_v8_gene_median_tpm.gct.gz"
    want = {"SLC5A2","SLC5A1","NPPA","NPPB","TNNT2","MYH7"}
    with gzip.open(path, "rt") as f:
        f.readline(); f.readline()
        header = f.readline().rstrip("\n").split("\t")
        tissues = header[2:]
        out = {}
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p[1] in want:
                vals = {t: float(v) for t,v in zip(tissues, p[2:])}
                out[p[1]] = vals
    keys = ["Kidney - Cortex","Kidney - Medulla","Heart - Left Ventricle","Heart - Atrial Appendage","Small Intestine - Terminal Ileum","Liver","Whole Blood"]
    print("GTEx v8 median TPM")
    for g, vals in out.items():
        print(g, {k: round(vals[k], 4) for k in keys})
    return out

def gtex_counts():
    attrs = {}
    with open(ROOT/"data"/"GTEx_v8_sample_attrs_heart_kidney.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row.get("SMAFRZE")=="RNASEQ" and row["SMTSD"] in {"Heart - Left Ventricle","Heart - Atrial Appendage","Kidney - Cortex","Kidney - Medulla"}:
                attrs[row["SAMPID"]] = row["SMTSD"]
    with open(ROOT/"data"/"gtex_v8_slc5_reads.tsv") as f:
        header = f.readline().rstrip("\n").split("\t")
        data = {}
        for line in f:
            p = line.rstrip("\n").split("\t")
            data[p[1]] = {header[i]: float(p[i]) for i in range(2, len(header))}
    print("GTEx v8 gene read counts")
    for gene, mp in data.items():
        by = defaultdict(list)
        for sid, tis in attrs.items():
            if sid in mp:
                by[tis].append(mp[sid])
        for tis, vs in by.items():
            vs = np.array(vs)
            print(f"  {gene} {tis} n={len(vs)} median={np.median(vs):.1f} mean={vs.mean():.1f} frac0={(vs==0).mean():.3f} frac_ge10={(vs>=10).mean():.3f}")

def gwas():
    path = ROOT/"gwas"/"GCST90726620_chr16_slc5a2_pm500kb.tsv"
    rows=[]
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.append({"pos":int(r["base_pair_location"]), "p":float(r["p_value"]), "beta":float(r["beta"]), "se":float(r["standard_error"]), "eaf":float(r["effect_allele_frequency"]), "rs":r["rsid"], "N":float(r["N_total"]), "n_case":float(r["n_case"])})
    gene_lo, gene_hi = 31494323, 31502181
    def filt(sel, maf=0.01, nmin=400000):
        return [r for r in sel if r["se"]>0 and min(r["eaf"],1-r["eaf"])>=maf and r["N"]>=nmin]
    regions = {
        "gene": [r for r in rows if gene_lo<=r["pos"]<=gene_hi],
        "pm50kb": [r for r in rows if gene_lo-50000<=r["pos"]<=gene_hi+50000],
        "pm500kb": rows,
    }
    print("GCST90726620 non-ischemic HFrEF, GRCh37")
    print("window variants", len(rows), "pos", rows[0]["pos"], rows[-1]["pos"], "n_case median", np.median([r["n_case"] for r in rows]), "N median", np.median([r["N"] for r in rows]))
    for name, sel in regions.items():
        use = filt(sel)
        ps = np.array([r["p"] for r in use])
        chi = np.array([(r["beta"]/r["se"])**2 for r in use])
        lam = np.median(chi)/chi2.ppf(0.5,1)
        pc = np.clip(ps, 1e-15, 1-1e-15)
        acat = 0.5 - np.arctan(np.mean(np.tan((0.5-pc)*np.pi)))/np.pi
        top = min(use, key=lambda r:r["p"])
        bonf = min(1, top["p"]*len(use))
        print(f"  {name} n={len(use)} min_p={top['p']:.6g} rs={top['rs']} pos={top['pos']} beta={top['beta']} se={top['se']} bonf={bonf:.4g} lambda={lam:.3f} acat={acat:.4g}")
    best = min(rows, key=lambda r:r["p"])
    print("  best distance to SLC5A2", min(abs(best["pos"]-gene_lo), abs(best["pos"]-gene_hi)))

def contacts():
    s = PDBParser(QUIET=True).get_structure("8hez", str(ROOT/"structures"/"8HEZ.pdb"))
    lig = next(r for r in s[0]["A"].get_residues() if r.resname=="LE6")
    lig_atoms=[a for a in lig.get_atoms() if a.element!="H"]
    hits=[]
    for res in s[0]["A"].get_residues():
        if res.id[0]!=" ":
            continue
        pairs=[]
        for pa in res.get_atoms():
            if pa.element=="H":
                continue
            for la in lig_atoms:
                d=float(np.linalg.norm(pa.get_coord()-la.get_coord()))
                if d<=4.0:
                    pairs.append(d)
        if pairs:
            hits.append((min(pairs), res.resname, res.id[1], len(pairs)))
    hits.sort()
    print("8HEZ LE6 contacts <=4A", len(hits))
    for h in hits:
        print(f"  {h[1]}{h[2]} min {h[0]:.2f} pairs {h[3]}")

if __name__ == "__main__":
    gtex_medians()
    gtex_counts()
    gwas()
    contacts()
