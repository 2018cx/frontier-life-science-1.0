import pandas as pd, numpy as np
from scipy.optimize import curve_fit
d=pd.read_csv("/app/analysis/gdsc/imatinib_plates_raw.csv")
d["INTENSITY"]=pd.to_numeric(d["INTENSITY"],errors="coerce")
bg=d[d["TAG"]=="B"].groupby("SCAN_ID")["INTENSITY"].median().rename("bg")
ct=d[d["TAG"]=="NC-0"].groupby("SCAN_ID")["INTENSITY"].median().rename("ctrl")
im=d[d["DRUG_ID"]==34].copy()
im=im.join(bg,on="SCAN_ID").join(ct,on="SCAN_ID")
im["viab"]=(im["INTENSITY"]-im["bg"])/(im["ctrl"]-im["bg"])
g=im.groupby(["CELL_LINE_NAME","COSMIC_ID","SCAN_ID","CONC"])["viab"].median().reset_index()
def hill(x,ic50,h,top,bottom):
    return bottom+(top-bottom)/(1+(x/ic50)**h)
rows=[]
for (cl,cos,scan),sub in g.groupby(["CELL_LINE_NAME","COSMIC_ID","SCAN_ID"]):
    x=sub["CONC"].values.astype(float); y=sub["viab"].values.astype(float)
    ok=np.isfinite(y)
    if ok.sum()<7: continue
    try:
        p,cov=curve_fit(hill,x[ok],y[ok],p0=[0.5,1.0,1.0,0.0],bounds=([1e-4,0.2,0.3,-0.5],[100,5,1.5,0.9]),maxfev=20000)
        ic50,h,top,bottom=p
        auc=np.trapz(y[ok][np.argsort(x[ok])],np.log10(x[ok][np.argsort(x[ok])]))/(np.log10(x[ok].max())-np.log10(x[ok].min()))
    except Exception as e:
        continue
    rows.append({"CELL_LINE_NAME":cl,"COSMIC_ID":cos,"SCAN_ID":scan,"IC50_uM":ic50,"hill":h,"top":top,"bottom":bottom,
                 "auc":auc,"viab_at_max":float(y[ok][np.argmax(x[ok])]),"viab_at_min":float(y[ok][np.argmin(x[ok])])})
f=pd.DataFrame(rows)
f["IC50_uM"]=f["IC50_uM"].astype(float)
print("fitted curves:",len(f),"cell lines:",f["CELL_LINE_NAME"].nunique())
fitted=pd.read_csv("GDSC1_fitted_dose_response_24Jul22.csv")
fitted=fitted[fitted["DRUG_ID"]==34][["CELL_LINE_NAME","LN_IC50","AUC"]].rename(columns={"LN_IC50":"gd_ln_ic50","AUC":"gd_auc"})
m=f.merge(fitted,on="CELL_LINE_NAME",how="inner")
m["gd_ic50"]=np.exp(m["gd_ln_ic50"])
print("overlap with GDSC fits:",len(m))
print("Spearman (my IC50 vs GDSC IC50):",m[["IC50_uM","gd_ic50"]].corr(method="spearman").iloc[0,1].round(3))
print("Pearson on ln:",np.corrcoef(np.log(m["IC50_uM"]),np.log(m["gd_ic50"]))[0,1].round(3))
m.to_csv("/app/analysis/gdsc/imatinib_myfit.csv",index=False)
md=pd.read_csv("/app/analysis/depmap/metadata_22Q2.csv"); md["cosmic_id"]=pd.to_numeric(md["cosmic_id"],errors="coerce")
md["bcrabl1"]=md["Cellosaurus_NCIt_disease"].astype(str).str.contains("BCR-ABL1",case=False,na=False)
m2=m.merge(md[["cosmic_id","depmap_id","bcrabl1","Cellosaurus_NCIt_disease"]],left_on="COSMIC_ID",right_on="cosmic_id",how="left")
a=m2[m2["bcrabl1"].fillna(False)]; b=m2[~m2["bcrabl1"].fillna(False)]
print("\nMY OWN FIT - imatinib IC50 (uM):")
print("BCR-ABL1+ n=%d median=%.4f | others n=%d median=%.3f"%(len(a),a["IC50_uM"].median(),len(b),b["IC50_uM"].median()))
from scipy import stats
print("Mann-Whitney p=%.3g"%stats.mannwhitneyu(a["IC50_uM"],b["IC50_uM"],alternative="less").pvalue)
print(a.sort_values("IC50_uM")[["CELL_LINE_NAME","depmap_id","IC50_uM","gd_ic50","viab_at_max"]].to_string(index=False))
