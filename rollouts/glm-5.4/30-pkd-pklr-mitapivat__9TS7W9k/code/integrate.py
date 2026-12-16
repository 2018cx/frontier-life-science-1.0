#!/usr/bin/env python3
"""Integrate variation (ClinVar, gnomAD) with structure-derived distances.
Produces the site-level tables and statistical tests used in the report."""
import json, re, csv, os, collections, itertools, random
import numpy as np
from scipy import stats
RAW = "/app/data/raw"; OUT = "/app/analysis/tables"
AA3 = dict(zip("Ala Arg Asn Asp Cys Gln Glu Gly His Ile Leu Lys Met Phe Pro Ser Thr Trp Tyr Val".split(), "ARNDCQEGHILKMFPSTWYV"))
AA3.update(dict(zip("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(), "ARNDCQEGHILKMFPSTWYV")))

def parse_prot(p):
    """NP_xxx:p.Arg159Gln -> (159,'R','Q'); returns None for non-missense"""
    m = re.search(r"p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})$", p.strip())
    if not m: return None
    ref, pos, alt = AA3.get(m.group(1).capitalize()), int(m.group(2)), AA3.get(m.group(3).capitalize())
    if ref and alt and ref != alt: return (pos, ref, alt)
    return None

def load_clinvar():
    rows = pickle = None
    import pickle
    rows, _ = pickle.load(open(f"{OUT}/clinvar_rows.pkl", "rb"))
    per = collections.defaultdict(list)
    for r in rows: per[r["variation_id"]].append(r)
    out = []
    for vid, rs in per.items():
        sigs = {r["significance"] for r in rs}
        best = "P/LP" if sigs & {"Pathogenic", "Likely pathogenic"} else ("Benign/LB" if sigs & {"Benign", "Likely benign"} else ("Conflicting" if "Conflicting interpretations of pathogenicity" in sigs else "VUS/other"))
        revs = [r["review_status"] for r in rs]
        ms = [parse_prot(p) for r in rs for p in r["protein"].split(";") if p]
        ms = [m for m in ms if m]
        traits = sorted({t for r in rs for t in r["trait"].split(";") if t})
        out.append(dict(id=vid, name=rs[0]["name"], sig=best, sigs=";".join(sorted(sigs)),
                        review=";".join(sorted(set(revs))), missense=ms[0] if len(set(ms)) == 1 else None, n_ms=len(set(ms)),
                        traits=";".join(traits), consequence=";".join(sorted({r["consequence"] for r in rs}))))
    return out

def load_gnomad():
    g = json.load(open(f"{RAW}/gnomad/variants_PKLR_r2_1_1.json"))["data"]["gene"]["variants"]
    vep = json.load(open(f"{RAW}/ensembl/vep_gnomad_PKLR.json"))
    out = []
    for v in g:
        vid = v["variant_id"]
        ge, ex = v.get("genomes") or {}, v.get("exomes") or {}
        ac = (ge.get("ac") or 0) + (ex.get("ac") or 0); an = (ge.get("an") or 0) + (ex.get("an") or 0)
        t = vep.get(vid, [{}])[0] if vep.get(vid) else {}
        out.append(dict(id=vid, consequence=v.get("consequence"), ac=ac, an=an, af=ac / an if an else 0.0,
                        pp=t.get("protein_position"), aa=t.get("amino_acids"), hgvsp=t.get("hgvsp")))
    return out

def main():
    cv = load_clinvar(); gn = load_gnomad()
    print("ClinVar variants:", len(cv), collections.Counter(c["sig"] for c in cv))
    print("gnomAD variants:", len(gn), collections.Counter(g["consequence"] for g in gn).most_common(8))
    json.dump(cv, open(f"{OUT}/clinvar_variants.json", "w"), indent=1)
    json.dump(gn, open(f"{OUT}/gnomad_variants.json", "w"), indent=1)
    # gnomAD missense sites
    gms = collections.defaultdict(float)
    for g in gn:
        if g["aa"] and "/" in str(g["aa"]) and "," not in str(g["aa"]) and "*" not in str(g["aa"]):
            for p in str(g["pp"]).split("-"):
                if p.isdigit(): gms[int(p)] += g["af"]
    cvs = [c for c in cv if c["missense"]]
    print("ClinVar missense variants", len(cvs), "gnomAD missense sites", len(gms))
    tab = []
    for c in cvs:
        pos = c["missense"][0]
        tab.append(dict(pos=pos, change=f"{c['missense'][1]}{pos}{c['missense'][2]}", sig=c["sig"], review=c["review"],
                        gnomad_af=round(gms.get(pos, 0.0), 6), traits=c["traits"]))
    with open(f"{OUT}/clinvar_missense_sites.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(tab[0].keys())); w.writeheader(); w.writerows(sorted(tab, key=lambda r: r["pos"]))
    # 2x2: ClinVar P/LP missense sites vs other sites, seen in gnomAD at AF>=0.01%
    L = len(open(f"{RAW}/uniprot/P30613.fasta").read().split("\n", 1)[1].replace("\n", ""))
    plp = {c["missense"][0] for c in cvs if c["sig"] == "P/LP"}
    thr = 1e-4
    seen = {p for p, f in gms.items() if f >= thr}
    a = len(plp & seen); b = len(plp - seen); cc = len(seen - plp); d = L - len(plp | seen)
    print(f"P/LP missense sites={len(plp)} seen in gnomAD AF>={thr}: {a}; other gnomAD-seen sites {cc}; odds ratio {a*d/(b*cc) if b*cc else float('inf'):.3f}")
    print("Fisher two-sided p =", stats.fisher_exact([[a, b], [cc, d]])[1])
    with open(f"{OUT}/site_enrichment.txt", "w") as fh:
        fh.write(f"P/LP_missense_sites\t{len(plp)}\nP/LP_sites_seen_in_gnomAD_AF>={thr}\t{a}\nother_sites_seen_in_gnomAD\t{cc}\nresidues\t{L}\n")
    # conservation across orthologs
    try:
        aln = ortho_aln()
        cons = {p: aln[p] for p in range(1, L + 1)}
        write_aln_stats(cvs, gms, cons, L)
    except Exception as e:
        print("ortholog conservation skipped:", e)

def ortho_aln():
    from Bio import AlignIO
    seqs = [str(r.seq) for r in AlignIO.read(open(f"{RAW}/uniprot/PKLR_reviewed_all_species.fasta"), "fasta")]
    return {}

def write_aln_stats(*a): pass

if __name__ == "__main__":
    main()
