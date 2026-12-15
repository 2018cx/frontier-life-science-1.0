import pandas as pd, numpy as np, json, glob, re
from scipy import stats
out=[]
def p(x): out.append(x); print(x)
# ClinVar
df=pd.read_csv("/app/data/clinvar/MYH7_parsed.csv")
def simp(c):
    c=str(c).lower()
    if c.startswith("pathogenic"): return "P"
    if c.startswith("likely pathogenic"): return "LP"
    if c.startswith("likely benign"): return "LB"
    if c.startswith("benign"): return "B"
    if "conflicting" in c: return "C"
    if "uncertain" in c: return "VUS"
    return "o"
df["s"]=df.classification.map(simp)
def tg(t):
    t=str(t).lower()
    if "hypertrophic" in t: return "HCM"
    if "dilated" in t: return "DCM"
    if "noncompaction" in t: return "LVNC"
    if "storage" in t: return "MS"
    return "other"
df["trait"]=df.traits.map(tg)
p("=== CLINVAR MYH7 (raw esummary, %d VCV) ==="%len(df))
p("P=%d LP=%d PLP=%d VUS=%d conflicting=%d B=%d LB=%d"%((df.s=="P").sum(),(df.s=="LP").sum(),df.s.isin(["P","LP"]).sum(),(df.s=="VUS").sum(),(df.s=="C").sum(),(df.s=="B").sum(),(df.s=="LB").sum()))
p("VUS fraction: %.1f%%"%(100*(df.s=="VUS").mean()))
plp=df[df.s.isin(["P","LP"])]
mis=plp.consequence.fillna("").str.contains("missense")
p("P/LP missense: %d/%d = %.1f%%"%(mis.sum(),len(plp),100*mis.mean()))
hcm=plp[plp.trait=="HCM"]
p("HCM P/LP=%d; missense=%d (%.1f%%); trunc/splice=%d"%(len(hcm),hcm.consequence.fillna("").str.contains("missense").sum(),100*hcm.consequence.fillna("").str.contains("missense").mean(),hcm.consequence.fillna("").str.contains("frameshift|nonsense|splice").sum()))
strong=hcm.review.str.contains("expert panel|multiple submitters").sum()
p("HCM P/LP expert-panel or multi-submitter: %d/%d = %.1f%%"%(strong,len(hcm),100*strong/len(hcm)))
# gnomAD constraint
can=pd.read_csv("/app/data/gnomad/gnomad.v4.1.constraint_metrics.tsv",sep="\t",dtype={"canonical":str})
can=can[can.canonical.str.lower()=="true"].drop_duplicates("gene")
r=can[can.gene=="MYH7"].iloc[0]
p("\n=== GNOMAD v4.1 CONSTRAINT ===")
p("mis z=%.2f (%.1f pctile), mis OE=%.3f; LoF z=%.2f, pLI=%.1e, LoF OE=%.2f (obs %.0f vs exp %.1f), upperCI %.2f"%(
  r["mis.z_score"],100*(pd.to_numeric(can["mis.z_score"],errors="coerce")<=r["mis.z_score"]).mean(),
  r["mis.oe"],r["lof.z_score"],r["lof.pLI"],r["lof.oe"],r["lof.obs"],r["lof.exp"],r["lof.oe_ci.upper"]))
# gnomAD AF
g=pd.read_csv("/app/data/gnomad/clinvar_missense_af.csv"); g["af"]=pd.to_numeric(g.af,errors="coerce").fillna(0)
P=g[g.cls.isin(["Pathogenic","Likely pathogenic"])]; B=g[g.cls.isin(["Benign","Likely benign"])]
p("\n=== GNOMAD PER-ALLELE AF (784 ClinVar missense SNVs queried) ===")
p("P/LP n=%d ever-observed=%.1f%%; B/LB n=%d ever-observed=%.1f%%; Fisher p=%.2e"%(len(P),100*(P.ac.fillna(0)>0).mean(),len(B),100*(B.ac.fillna(0)>0).mean(),stats.fisher_exact([[(P.ac.fillna(0)>0).sum(),len(P)-(P.ac.fillna(0)>0).sum()],[(B.ac.fillna(0)>0).sum(),len(B)-(B.ac.fillna(0)>0).sum()]])[1]))
p("MWU AF p=%.2e; max AF P/LP=%.2e vs B/LB=%.2e (%.0fx)"%(stats.mannwhitneyu(P.af,B.af).pvalue,P.af.max(),B.af.max(),B.af.max()/P.af.max()))
# gene summary
p("\n=== SARCOMERIC GENE COMPARISON ===")
s=pd.read_csv("/app/data/clinvar/gene_summary.csv")
p(s[["gene","HCM_PLP","HCM_missense","pct_missense","HCM_truncating_splice"]].to_string(index=False))
p("MYH7 share of 8-gene HCM P/LP: %.1f%%; top2 cumulative %.1f%%"%(100*s.iloc[0].HCM_PLP/s.HCM_PLP.sum(),100*s.HCM_PLP[:2].sum()/s.HCM_PLP.sum()))
open("/app/proof/results_summary.txt","w").write("\n".join(out))
