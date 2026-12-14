import pandas as pd, numpy as np
from scipy import stats
from pathlib import Path

raw = pd.read_csv("data/geo/GSE147507_RawReadCounts_Human.tsv.gz", sep="\t", index_col=0)
raw = raw[~raw.index.duplicated(keep="first")]
libsize = raw.sum(axis=0)
cpm = raw.div(libsize, axis=1) * 1e6
logcpm = np.log2(cpm + 0.5)

contrasts = {
 "S1_NHBE":            (["Series1_NHBE_Mock_1","Series1_NHBE_Mock_2","Series1_NHBE_Mock_3"],
                        ["Series1_NHBE_SARS-CoV-2_1","Series1_NHBE_SARS-CoV-2_2","Series1_NHBE_SARS-CoV-2_3"]),
 "S2_A549":            (["Series2_A549_Mock_1","Series2_A549_Mock_2","Series2_A549_Mock_3"],
                        ["Series2_A549_SARS-CoV-2_1","Series2_A549_SARS-CoV-2_2","Series2_A549_SARS-CoV-2_3"]),
 "S5_A549":            (["Series5_A549_Mock_1","Series5_A549_Mock_2","Series5_A549_Mock_3"],
                        ["Series5_A549_SARS-CoV-2_1","Series5_A549_SARS-CoV-2_2","Series5_A549_SARS-CoV-2_3"]),
 "S6_A549ACE2":        (["Series6_A549-ACE2_Mock_1","Series6_A549-ACE2_Mock_2","Series6_A549-ACE2_Mock_3"],
                        ["Series6_A549-ACE2_SARS-CoV-2_1","Series6_A549-ACE2_SARS-CoV-2_2","Series6_A549-ACE2_SARS-CoV-2_3"]),
 "S7_Calu3":           (["Series7_Calu3_Mock_1","Series7_Calu3_Mock_2","Series7_Calu3_Mock_3"],
                        ["Series7_Calu3_SARS-CoV-2_1","Series7_Calu3_SARS-CoV-2_2","Series7_Calu3_SARS-CoV-2_3"]),
 "S16_A549ACE2":       (["Series16_A549-ACE2_Mock_1","Series16_A549-ACE2_Mock_2","Series16_A549-ACE2_Mock_3"],
                        ["Series16_A549-ACE2_SARS-CoV-2_1","Series16_A549-ACE2_SARS-CoV-2_2","Series16_A549-ACE2_SARS-CoV-2_3"]),
}
def bh(p):
    p=np.asarray(p,float); n=len(p); out=np.full(n,np.nan)
    ok=~np.isnan(p); order=np.argsort(p[ok]); idx=np.where(ok)[0][order]
    ranked=p[idx]; k=np.arange(1,len(ranked)+1)
    q=np.minimum.accumulate((ranked*len(ranked)/k)[::-1])[::-1]
    out[idx]=np.clip(q,0,1); return out

allres={}
for name,(mock,inf) in contrasts.items():
    m=logcpm[mock]; i=logcpm[inf]
    lfc=i.mean(axis=1)-m.mean(axis=1)
    t,pv=stats.ttest_ind(i.T.values, m.T.values, equal_var=False)
    q=bh(pv)
    res=pd.DataFrame({"log2FC":lfc,"p":pv,"FDR":q,
                      "meanCPM_mock":cpm[mock].mean(axis=1),
                      "meanCPM_inf":cpm[inf].mean(axis=1)})
    res["pctile_absLFC"]= (res["log2FC"].abs().rank(pct=True)*100).round(1)
    allres[name]=res
    res.to_csv(f"results/DE_{name}.tsv", sep="\t")

# patient lung (2 vs 2, no inferential claim)
m=["Series15_HealthyLungBiopsy_1","Series15_HealthyLungBiopsy_2"]
i=["Series15_COVID19Lung_1","Series15_COVID19Lung_2"]
lung=pd.DataFrame({"log2FC":logcpm[i].mean(axis=1)-logcpm[m].mean(axis=1),
                   "meanCPM_healthy":cpm[m].mean(axis=1),"meanCPM_covid":cpm[i].mean(axis=1)})
lung["pctile_absLFC"]=(lung["log2FC"].abs().rank(pct=True)*100).round(1)
lung.to_csv("results/DE_S15_patientlung.tsv", sep="\t")

keys=["AAK1","GAK","BMP2K","STK16","ACE2","TMPRSS2","CTSL","CLTC","AP2M1","GAPDH","ACTB","IFNB1","CXCL10","IL6"]
tab=[]
for name,res in allres.items():
    for g in keys:
        if g in res.index:
            r=res.loc[g]
            tab.append([name,g,round(r.log2FC,3),f"{r.p:.3g}",f"{r.FDR:.3g}",round(r.meanCPM_mock,2),round(r.meanCPM_inf,2),r.pctile_absLFC])
for g in keys:
    if g in lung.index:
        r=lung.loc[g]
        tab.append(["S15_patientLung",g,round(r.log2FC,3),"NA","NA",round(r.meanCPM_healthy,2),round(r.meanCPM_covid,2),r.pctile_absLFC])
out=pd.DataFrame(tab,columns=["contrast","gene","log2FC","p","FDR","meanCPM_grp1","meanCPM_grp2","pctile_absLFC"])
out.to_csv("results/gse147507_keygenes.tsv", sep="\t", index=False)
print(out.to_string(index=False))
print()
# genome-wide summary: how many genes FDR<0.05 & |lfc|>1 per contrast
for name,res in allres.items():
    sig=((res.FDR<0.05)&(res.log2FC.abs()>1)).sum()
    a=res.loc["AAK1"]
    print(f"{name}: sig_genes={sig}, AAK1 lfc={a.log2FC:.3f} FDR={a.FDR:.3g} pctile={a.pctile_absLFC}")
