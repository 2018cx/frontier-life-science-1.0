"""Is the nominal LDL-C association of ACLY eQTL variants explained by linkage with the neighbouring LDL locus?
Pairwise LD (1000 Genomes CEU) from Ensembl REST for each tissue's lead ACLY eQTL vs the regional LDL lead SNP,
plus gene annotation of the regional LDL SNPs (Ensembl overlap)."""
import sys; sys.path.insert(0, "/app/analysis"); import net, json, pandas as pd, numpy as np
lead = pd.read_csv("/app/analysis/tables/ACLY_lead_eqtl_wald.csv"); E = pd.read_csv("/app/analysis/tables/GTEx_v8_ACLY_egenes.csv")
rs = dict(zip(E.variant_id, E.rs_id_dbSNP151_GRCh38p7))
k = pd.read_csv("/app/analysis/tables/gwas_kanai_chr17_window.csv")
vid = lambda pos, ea, oa: f"17:{int(pos)}:{ea}:{oa}"
reg = k.loc[k.p.idxmin()]; print("regional LDL lead (Kanai, ACLY +/-500kb):", vid(reg.pos38, reg.ea, reg.oa), reg.pos38, reg.p)
vid = lambda pos, ea, oa: f"17:{int(pos)}:{ea}:{oa}"
def ld(a, b):
    try:
        st, raw, hd = net.get(f"https://rest.ensembl.org/ld/human/{a}/{b}?population_name=1000GENOMES:phase_3:CEU&content-type=application/json", quiet=True, timeout=40)
        if st == 200 and raw.strip() not in (b"", b"[]"):
            d = json.loads(raw); return d[0].get("r2"), d[0].get("d_prime")
    except Exception as e: pass
    return None, None
rows = []
for _, r in lead.iterrows():
    r2, dp = ld(vid(r.pos38, r.ea, r.oa), vid(reg.pos38, reg.ea, reg.oa))
    rows.append(dict(tissue=r.tissue, aclay_lead=vid(r.pos38, r.ea, r.oa), rs=rs.get(r.variant_id), ldl_p=float(r.ldl_p_kanai) if pd.notna(r.ldl_p_kanai) else None, r2_with_regional_ldl_lead=r2, dprime=dp))
R = pd.DataFrame(rows); print(R.round(3).to_string()); R.to_csv("/app/analysis/tables/ACLY_eqtl_lead_LD_with_LDL_lead.csv", index=False)
# annotate regional LDL SNPs (Ensembl overlap, GRCh38)
ann = {}
for pos in [41811190, 41884877, 41916687, 41844867]:
    st, raw, hd = net.get(f"https://rest.ensembl.org/overlap/region/human/17:{pos-1}-{pos}?feature=gene;content-type=application/json", quiet=True, timeout=40)
    try: genes = sorted(set(g["external_name"] or g["id"] for g in json.loads(raw)))
    except Exception: genes = []
    ann[pos] = genes; print(pos, "genes overlapping:", genes)
st, raw, hd = net.get("https://rest.ensembl.org/overlap/region/human/17:42074049-42474049?feature=gene;content-type=application/json", quiet=True, timeout=40)
gl = json.loads(raw); ann["regional_lead_neighbourhood"] = sorted(set((g.get("external_name") or g["id"]) + "(" + g["biotype"] + ")" for g in gl)); print("genes within 200kb of regional LDL lead:", ann["regional_lead_neighbourhood"])
json.dump(ann, open("/app/analysis/tables/regional_snp_genes.json", "w"), indent=1)
