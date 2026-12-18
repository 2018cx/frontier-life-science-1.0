#!/usr/bin/env python3
"""Paired damaged (medial, MT) vs less-damaged (outer lateral, oLT) OA cartilage, GSE152805.
Three donors. CTSS compared within donor in cartilage-like cells.
"""
import gzip, tarfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

TAR = Path("/app/analysis/data/gse152/GSE152805_RAW.tar")
OUT = Path("/app/analysis/out")
SAMPLES = [
    ("GSM4626766_OA_oLT_113", "113", "oLT"),
    ("GSM4626767_OA_oLT_116", "116", "oLT"),
    ("GSM4626768_OA_oLT_118", "118", "oLT"),
    ("GSM4626769_OA_MT_113", "113", "MT"),
    ("GSM4626770_OA_MT_116", "116", "MT"),
    ("GSM4626771_OA_MT_118", "118", "MT"),
]
PANELS = {
    "chondrocyte": ["COL2A1", "ACAN", "SOX9", "COMP", "COL9A1"],
    "catabolic": ["MMP13", "ADAMTS5", "ADAMTS4", "MMP1", "MMP3", "TNFAIP6"],
    "fibro": ["COL1A1", "COL1A2", "COL3A1", "ASPN", "POSTN"],
    "hypertrophic": ["COL10A1", "IBSP", "MMP13", "RUNX2"],
    "immune": ["PTPRC", "LYZ", "CD68", "HLA-DRA", "CD74"],
}
EXTRA = ["CTSS", "CTSK", "PRG4", "SPP1"]
FOCUS = sorted(set(sum(PANELS.values(), [])) | set(EXTRA))

def member_map(tf):
    names = tf.getnames()
    return names

def read_genes_from_bytes(b):
    genes=[]
    with gzip.GzipFile(fileobj=__import__("io").BytesIO(b)) as f:
        for line in f:
            parts=line.decode().rstrip("\n").split("\t")
            genes.append(parts[1] if len(parts)>1 else parts[0])
    return genes

def stream_selected(tf, member, row_to_out, n_keep):
    f = tf.extractfile(member)
    # gzip
    import io
    dec = gzip.GzipFile(fileobj=f)
    line=dec.readline()
    while line.startswith(b"%"):
        line=dec.readline()
    n_genes, n_cells, n_entries = map(int, line.split())
    lib=np.zeros(n_cells, dtype=np.float64)
    ndet=np.zeros(n_cells, dtype=np.int32)
    counts=np.zeros((n_keep, n_cells), dtype=np.float32)
    for line in dec:
        r,c,v=line.split()
        r=int(r)-1; c=int(c)-1; v=float(v)
        lib[c]+=v; ndet[c]+=1
        out=row_to_out.get(r)
        if out is not None:
            counts[out,c]+=v
    return counts, lib, ndet

def main():
    tf=tarfile.open(TAR, "r")
    names=tf.getnames()
    # genes from first cartilage sample
    gname=[n for n in names if n.endswith("OA_oLT_113.genes.tsv.gz")][0]
    genes=read_genes_from_bytes(tf.extractfile(gname).read())
    g2i={}
    for i,g in enumerate(genes):
        g2i.setdefault(g,i)
    keep=[g for g in FOCUS if g in g2i]
    print("missing", [g for g in FOCUS if g not in g2i], "nkeep", len(keep))
    row_to_out={g2i[g]:i for i,g in enumerate(keep)}
    rows=[]
    for stem, donor, site in SAMPLES:
        m=[n for n in names if n.endswith(stem+".matrix.mtx.gz")][0]
        print("reading", stem, flush=True)
        counts, lib, ndet = stream_selected(tf, m, row_to_out, len(keep))
        qc=(lib>=500)&(ndet>=200)&(lib<=60000)
        norm=np.log1p(counts/np.maximum(lib,1)*1e4)
        scores={}
        for name, panel in PANELS.items():
            gi=[keep.index(g) for g in panel if g in keep]
            scores[name]=norm[gi].mean(axis=0)
        ecm=scores["chondrocyte"]+scores["fibro"]+scores["hypertrophic"]
        cart=qc & (ecm>=0.15) & (scores["chondrocyte"]+0.05 >= scores["immune"])
        immune=qc & (scores["immune"]>=0.25) & (scores["immune"]>ecm)
        ctss=keep.index("CTSS")
        for subset, mask in (("all_qc", qc), ("cartilage_like", cart), ("immune_like", immune)):
            if mask.sum()<10:
                rows.append({"donor":donor,"site":site,"subset":subset,"n":int(mask.sum()),"pct_ctss":np.nan,"mean_log":np.nan,"cpm":np.nan})
                continue
            rows.append({
                "donor":donor,"site":site,"subset":subset,"n":int(mask.sum()),
                "pct_ctss":float((counts[ctss,mask]>0).mean()),
                "mean_log":float(norm[ctss,mask].mean()),
                "cpm":float(counts[ctss,mask].sum()/lib[mask].sum()*1e6),
                "mean_catabolic":float(scores["catabolic"][mask].mean()),
                "mean_chondro":float(scores["chondrocyte"][mask].mean()),
                "mean_immune":float(scores["immune"][mask].mean()),
            })
        # pseudobulk logcpm for focus in cartilage
        if cart.sum()>=20:
            total=lib[cart].sum()
            summed=counts[:,cart].sum(axis=1)
            for g, raw in zip(keep, summed):
                cpm=raw/total*1e6
                rows.append({"donor":donor,"site":site,"subset":"pb_"+g,"n":int(cart.sum()),"cpm":float(cpm),"log2cpm1":float(np.log2(cpm+1))})
        print(stem, "qc", int(qc.sum()), "cart", int(cart.sum()), "immune", int(immune.sum()), flush=True)
    df=pd.DataFrame(rows)
    df.to_csv(OUT/"gse152805_paired.csv", index=False)
    print(df[df.subset.isin(["all_qc","cartilage_like","immune_like"])].to_string(index=False))
    # paired tests on cartilage cpm and pct
    cart=df[df.subset=="cartilage_like"].copy()
    wide=cart.pivot(index="donor", columns="site", values="cpm")
    print("\npaired cartilage CPM CTSS\n", wide)
    if set(["MT","oLT"]).issubset(wide.columns) and wide.dropna().shape[0]>=3:
        a=wide["MT"]; b=wide["oLT"]
        t,p=stats.ttest_rel(a,b)
        print("paired t", float(t), float(p), "mean MT-oLT", float((a-b).mean()))
    widep=cart.pivot(index="donor", columns="site", values="pct_ctss")
    print(widep)
    if set(["MT","oLT"]).issubset(widep.columns):
        t,p=stats.ttest_rel(widep["MT"], widep["oLT"])
        print("paired pct t", float(t), float(p), "mean diff", float((widep.MT-widep.oLT).mean()))
    # marker pseudobulk
    print("\nmarker log2cpm1 cartilage pseudobulk")
    for g in ["CTSS","MMP13","ADAMTS5","COL2A1","COL1A1","PRG4","PTPRC","CTSK"]:
        sub=df[df.subset=="pb_"+g]
        if sub.empty:
            print("missing", g); continue
        w=sub.pivot(index="donor", columns="site", values="log2cpm1")
        print(g)
        print(w.round(3))
        if set(["MT","oLT"]).issubset(w.columns):
            diff=(w["MT"]-w["oLT"]).dropna()
            if len(diff)>=3:
                t,p=stats.ttest_rel(w.loc[diff.index,"MT"], w.loc[diff.index,"oLT"])
                print("  diff", diff.round(3).to_dict(), "mean", round(float(diff.mean()),3), "p", float(p))

if __name__=="__main__":
    main()
