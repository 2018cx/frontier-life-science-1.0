import pandas as pd, numpy as np
from scipy.optimize import curve_fit
from scipy import stats
d=pd.read_csv("/app/analysis/gdsc/imatinib_plates_raw.csv")
d["INTENSITY"]=pd.to_numeric(d["INTENSITY"],errors="coerce")
bg=d[d["TAG"]=="B"].groupby("SCAN_ID")["INTENSITY"].median().rename("bg")
ct=d[d["TAG"]=="NC-0"].groupby("SCAN_ID")["INTENSITY"].median().rename("ctrl")
im=d[d["DRUG_ID"]==34].copy().join(bg,on="SCAN_ID").join(ct,on="SCAN_ID")
im["viab"]=(im["INTENSITY"]-im["bg"])/(im["ctrl"]-im["bg"])
# aggregate: median across replicate wells and plates, per cell line x concentration
g=im.groupby(["CELL_LINE_NAME","COSMIC_ID","CONC"])["viab"].median().reset_index()
def hill(x,ic50,h,top,bottom):
    return bottom+(top-bottom)/(1+(x/ic50)**h)
rows=[]
for (cl,cos),sub in g.groupby(["CELL_LINE_NAME","COSMIC_ID"]):
    sub=sub.sort_values("CONC"); x=sub["CONC"].values.astype(float); y=sub["viab"].values.astype(float)
    ok=np.isfinite(y); x,y=x[ok],y[ok]
    vmax=float(y[-1]); vmin=float(y[0])
    ic50=np.nan; inrange=False
    if vmax<0.5<vmin:
        try:
            p,_=curve_fit(hill,x,y,p0=[np.median(x),1.0,1.0,0.0],bounds=([x.min(),0.2,0.3,-0.5],[x.max(),5,1.5,0.9]),maxfev=20000)
            ic50=float(p[0]); inrange=True
        except Exception: pass
    auc=float(np.trapezoid(y,np.log10(x))/(np.log10(x.max())-np.log10(x.min())))
    rows.append({"CELL_LINE_NAME":cl,"COSMIC_ID":cos,"n_conc":len(x),"viab_max_conc":vmax,"viab_min_conc":vmin,
                 "IC50_uM_inrange":ic50,"ic50_in_range":inrange,"auc":auc,"max_conc":float(x.max())})
f=pd.DataFrame(rows)
md=pd.read_csv("/app/analysis/depmap/metadata_22Q2.csv"); md["cosmic_id"]=pd.to_numeric(md["cosmic_id"],errors="coerce")
md["bcrabl1"]=md["Cellosaurus_NCIt_disease"].astype(str).str.contains("BCR-ABL1",case=False,na=False)
m=f.merge(md[["cosmic_id","depmap_id","bcrabl1","Cellosaurus_NCIt_disease"]],left_on="COSMIC_ID",right_on="cosmic_id",how="left")
m["bcrabl1"]=m["bcrabl1"].fillna(False).astype(bool)
a=m[m["bcrabl1"]]; b=m[~m["bcrabl1"]]
print("cell lines analysed from raw intensities:",len(m),"| max conc tested:",f['max_conc'].max())
print("\n=== viability at 2 uM imatinib (raw-intensity derived) ===")
print("BCR-ABL1+ n=%d : median %.3f ; fraction <0.5 = %.2f"%(len(a),a['viab_max_conc'].median(),(a['viab_max_conc']<0.5).mean()))
print("others    n=%d : median %.3f ; fraction <0.5 = %.4f"%(len(b),b['viab_max_conc'].median(),(b['viab_max_conc']<0.5).mean()))
u,p=stats.mannwhitneyu(a['viab_max_conc'],b['viab_max_conc'],alternative="less"); print("Mann-Whitney p=%.3g"%p)
tab=pd.crosstab(m["bcrabl1"],m["viab_max_conc"]<0.5); print(tab)
odds,pf=stats.fisher_exact(tab.values,alternative="greater"); print("Fisher OR=%.1f p=%.3g"%(odds,pf))
print("\n=== my own IC50 (only curves crossing 50% inside the tested range) ===")
print("BCR-ABL1+ lines with in-range IC50: %d/%d"%(a['ic50_in_range'].sum(),len(a)))
print(a.sort_values("viab_max_conc")[["CELL_LINE_NAME","depmap_id","viab_max_conc","viab_min_conc","IC50_uM_inrange","auc"]].to_string(index=False))
print("\nothers with in-range IC50: %d/%d"%(b['ic50_in_range'].sum(),len(b)))
print(b[b['ic50_in_range']].sort_values("IC50_uM_inrange")[["CELL_LINE_NAME","depmap_id","viab_max_conc","IC50_uM_inrange","Cellosaurus_NCIt_disease"]].head(15).to_string(index=False))
m.to_csv("/app/analysis/gdsc/imatinib_rawfit_per_line.csv",index=False)
