import gzip, pandas as pd, numpy as np
exec(open("geo/array_pipeline.py").read().split('if __name__')[0])

def probes_for(tbl, annot, sym):
    ids=[i for i in tbl.index if annot.get(i,("",""))[0].upper()==sym.upper()]
    return tbl.loc[ids].apply(pd.to_numeric,errors="coerce")

# GSE24431 rat DRG
meta,tbl=load_series_matrix("geo/GSE24431_series_matrix.txt.gz")
titles=meta["!Sample_title"][0]; gsms=meta["!Sample_geo_accession"][0]; g2t=dict(zip(gsms,titles))
annot=load_annot("geo/GPL4135.annot.gz")
for s in ["Ptgs1","Ptgs2"]:
    pr=probes_for(tbl,annot,s)
    if len(pr):
        v=pr.median(axis=0)
        print("GSE24431",s,"(linear signal median probe):")
        print("  naive:", [round(x,1) for x in v[[g for g,t in g2t.items() if "naive" in t]]])
        print("  CFA :", [round(x,1) for x in v[[g for g,t in g2t.items() if "CFA" in t]]])

# GSE221834 Nav1.8
meta,tbl=load_series_matrix("geo/GSE221834_series_matrix.txt.gz")
titles=meta["!Sample_title"][0]; gsms=meta["!Sample_geo_accession"][0]; g2t=dict(zip(gsms,titles))
annot=load_annot("geo/GPL6246.annot.gz")
for s in ["Ptgs1","Ptgs2","Trpv1","Scn10a"]:
    pr=probes_for(tbl,annot,s)
    if len(pr):
        v=np.log2(pr.median(axis=0)+1)
        print("GSE221834",s,"log2 signal: CFA ipsi",[round(x,2) for x in v[[g for g,t in g2t.items() if "CFA Ipsilateral" in t]]],
              "CFA contra",[round(x,2) for x in v[[g for g,t in g2t.items() if "CFA Contralateral" in t]]])

# GSE65613
meta,tbl=load_series_matrix("geo/GSE65613_series_matrix.txt.gz")
titles=meta["!Sample_title"][0]; gsms=meta["!Sample_geo_accession"][0]; g2t=dict(zip(gsms,titles))
annot=load_annot("geo/GPL6246.annot.gz")
for s in ["Ptgs1","Ptgs2"]:
    pr=probes_for(tbl,annot,s)
    if len(pr):
        v=np.log2(pr.median(axis=0)+1)
        for k in ["CFA muscle","Saline muscle","CFA paw","Saline paw","Acid muscle"]:
            print("GSE65613",s,k,[round(x,2) for x in v[[g for g,t in g2t.items() if k in t]]])

# GSE3284 human endotoxemia PTGS2 trajectory (probe-level, log2)
meta,tbl=load_series_matrix("geo/GSE3284-GPL96_series_matrix.txt.gz")
titles=meta["!Sample_title"][0]; gsms=meta["!Sample_geo_accession"][0]; g2t=dict(zip(gsms,titles))
annot=load_annot("geo/GPL96.annot.gz")
import re
hours={g:int(re.search(r"Lysis_(\d+)_",t).group(1)) for g,t in g2t.items()}
for s in ["PTGS2","PTGS1","TNF","IL1B"]:
    pr=probes_for(tbl,annot,s)
    if not len(pr): print(s,"no probe"); continue
    v=np.log2(pr.median(axis=0)+1)
    print("\nGSE3284",s)
    for h in sorted(set(hours.values())):
        gg=[g for g,hh in hours.items() if hh==h]
        print(f"  t={h:>2}h n={len(gg)} mean={v[gg].mean():.2f} sd={v[gg].std():.2f}")
