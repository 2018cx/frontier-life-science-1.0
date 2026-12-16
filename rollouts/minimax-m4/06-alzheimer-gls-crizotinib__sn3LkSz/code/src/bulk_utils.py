"""Utilities: probe->gene mapping and module scores for the bulk AD datasets."""
import pandas as pd, numpy as np, re

def parse_platform(path):
    hdr=None; rows=[]; on=False
    with open(path, "r", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"): on=True; continue
            if line.startswith("!platform_table_end"): break
            if on:
                if hdr is None: hdr=line.rstrip("\n").split("\t")
                else: rows.append(line.rstrip("\n").split("\t"))
    return pd.DataFrame(rows, columns=hdr)

def gpl570_map(path):
    df=parse_platform(path)
    m=df[["ID","Gene Symbol"]].copy()
    m.columns=["probe","symbol"]
    m=m[m.symbol.notna() & (m.symbol!="") & (m.symbol!="---")]
    # expand multi-symbol probes (e.g. "GLS /// GLS2")
    out=[]
    for p,s in m.itertuples(index=False):
        for sym in str(s).split("///"):
            out.append((p, sym.strip()))
    return pd.DataFrame(out, columns=["probe","symbol"])

def gpl5175_map(path):
    df=parse_platform(path)
    out=[]
    for p,ga in zip(df["ID"], df["gene_assignment"]):
        if not isinstance(ga,str) or ga in ("---",""): continue
        syms=[]
        for chunk in ga.split("///"):
            parts=chunk.split("//")
            if len(parts)>=2:
                syms.append(parts[1].strip())
        for s in syms:
            out.append((str(p), s))
    return pd.DataFrame(out, columns=["probe","symbol"]).drop_duplicates()

def gene_level(X, mapping, genes):
    """Return DataFrame genes x samples using the probe with highest mean expression per gene."""
    X=X.copy(); X.index=X.index.astype(str)
    mp=mapping.copy(); mp["probe"]=mp["probe"].astype(str)
    mp=mp[mp.probe.isin(X.index)]
    means=X.loc[mp.probe.unique()].mean(axis=1)
    mp=mp.assign(mean=mp.probe.map(means))
    best=mp.sort_values("mean", ascending=False).drop_duplicates("symbol").set_index("symbol")["probe"]
    out={}
    for g in genes:
        if g in best.index:
            out[g]=X.loc[best[g]]
    return pd.DataFrame(out).T, best

REACTIVE = ["GFAP","VIM","SERPINA3","C3","IFITM3","CLU","CST3","APOE","S100A6","LGALS3","TIMP1","CD44","S100B","AQP4"]
ASTRO_ID = ["AQP4","GJA1","ALDH1L1","SLC1A2","SLC1A3","GLUL","FABP7","MAOB","AQP1","S100B"]
EXCITO = ["GRIN1","GRIN2A","GRIN2B","GRIN2C","GRIN2D","GRIA1","GRIA2","GRIA3","GRIA4","GRM1","GRM5",
          "CACNA1A","CACNA1B","CAMK2A","CAMK2B","NOS1","DLG4","HOMER1","SLC17A7","SLC17A6","SNAP25",
          "CALM1","RBFOX3"]                      # neuronal excitotoxicity axis (GLS/GLS2 deliberately excluded)
GLUT_CLEAR = ["SLC1A1","SLC1A2","SLC1A3","GLUL"]  # astrocytic glutamate uptake / recycling
NEURONAL = ["SNAP25","RBFOX3","SLC17A7","SYT1","SYN1","MAP2","TUBB3","NEFL"]
