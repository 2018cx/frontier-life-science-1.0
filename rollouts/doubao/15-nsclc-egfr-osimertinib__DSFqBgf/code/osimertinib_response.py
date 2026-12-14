import json, re
import numpy as np, pandas as pd
from scipy import stats
D="/app/analysis/data"; O="/app/analysis/out"
LUAD_TYPES=["Lung Adenocarcinoma","Bronchiolo-Alveolar Lung Carcinoma","Papillary Lung Adenocarcinoma"]

ml=pd.read_csv(f"{D}/model_list.csv.gz")
df=pd.read_excel(f"{D}/GDSC2.xlsx")
osi=df[df.DRUG_ID==1919].copy()
print("osimertinib-screened lines:", len(osi))

egfr=pd.read_csv(f"{D}/egfr_mutations_raw.csv")
eg=egfr[(egfr.coding=="t") & egfr.protein_mutation.notna() & ~egfr.protein_mutation.isin(["-","p.?"])]
pat=re.compile(r"74[6-9]|75[0-3]")
def status(events):
    l=bool((events.protein_mutation=="p.L858R").any())
    e=bool(((events["type"]=="deletion")&events.protein_mutation.str.contains("del")&
            events.protein_mutation.str.contains(pat)).any())
    t=bool((events.protein_mutation=="p.T790M").any())
    return pd.Series({"L858R":l,"ex19del":e,"T790M":t})
geno=eg.groupby("model_id").apply(status, include_groups=False)
any_ev=set(eg.model_id)

m=osi.merge(ml[["model_id","model_name","tissue","cancer_type_detail"]],
            left_on="SANGER_MODEL_ID", right_on="model_id", how="left")
m=m.merge(geno, left_on="SANGER_MODEL_ID", right_index=True, how="left")
m[["L858R","ex19del","T790M"]]=m[["L858R","ex19del","T790M"]].fillna(False)
m["activating"]=m.L858R|m.ex19del
m["egfr_group"]=np.where(m.ex19del,"ex19del",np.where(m.L858R,"L858R",
                 np.where(m.SANGER_MODEL_ID.isin(any_ev),"other","WT")))
m.to_csv(f"{O}/osimertinib_all_lines.csv", index=False)
print("joined models:", m.model_id.notna().sum(), "| tissue missing:", m.tissue.isna().sum())

def cliffs(x,y):
    x=np.asarray(x,float); y=np.asarray(y,float)
    return float(((x[:,None]>y[None,:]).sum()-(x[:,None]<y[None,:]).sum())/(len(x)*len(y)))
def comp(a,b,label):
    u,p=stats.mannwhitneyu(a,b,alternative="two-sided")
    return {"label":label,"n_a":len(a),"n_b":len(b),
            "a_median_LN_IC50":round(float(np.median(a)),3),"b_median_LN_IC50":round(float(np.median(b)),3),
            "a_median_AUC":None,"cliffs_delta":round(cliffs(a,b),3),"MWU_p":float(p)}
res={}
# ---- lung panel ----
lung=m[m.tissue=="Lung"].copy()
print("\nLUNG panel n =",len(lung)); print(lung.egfr_group.value_counts().to_dict())
mut=lung[lung.activating]; wt=lung[lung.egfr_group=="WT"]
res["lung"]={"n":len(lung),
  "group_counts":lung.egfr_group.value_counts().to_dict(),
  "ic50":comp(mut.LN_IC50, wt.LN_IC50, "LN_IC50 activating vs WT (lower=more sensitive)"),
  "auc":comp(mut.AUC, wt.AUC, "AUC activating vs WT (lower=more sensitive)")}
res["lung"]["per_group"]={}
for grp,v in lung.groupby("egfr_group"):
    res["lung"]["per_group"][grp]={"n":len(v),
        "median_LN_IC50":round(float(v.LN_IC50.median()),3),
        "median_AUC":round(float(v.AUC.median()),3),
        "IC50_uM_median":round(float(np.exp(v.LN_IC50.median())),4)}
# ---- LUAD spectrum ----
luad=lung[lung.cancer_type_detail.isin(LUAD_TYPES)]
res["luad_spectrum"]={"n":len(luad),"groups":luad.egfr_group.value_counts().to_dict()}
a=luad[luad.activating].LN_IC50; b=luad[luad.egfr_group=="WT"].LN_IC50
res["luad_spectrum"]["IC50_compare"]=comp(a,b,"LUAD activating vs WT")
# ---- pan-cancer ----
pm=m[m.activating]; pw=m[m.egfr_group=="WT"]
res["pancancer"]={"n_activating":len(pm),"n_WT":len(pw),
  "IC50_compare":comp(pm.LN_IC50,pw.LN_IC50,"pan-cancer activating vs WT"),
  "AUC_compare":comp(pm.AUC,pw.AUC,"pan-cancer AUC")}
# T790M effect within mutant lines
tpos=pm[pm.T790M]; tneg=pm[~pm.T790M]
if len(tpos)>=2 and len(tneg)>=2:
    res["T790M_within_mutants"]=comp(tpos.LN_IC50,tneg.LN_IC50,"T790M+ vs T790M- among mutants")
# KRAS-mutant lung negative control
kras=pd.read_csv(f"{D}/kras_mutations_raw.csv")
kr=kras[(kras.coding=="t")].dropna(subset=["protein_mutation"])
kras_mut=set(kr[kr.protein_mutation.str.contains(r"p\.(G12|G13|Q61|A146)")].model_id)
lk=lung[lung.SANGER_MODEL_ID.isin(kras_mut)]
res["KRASmut_lung_control"]={"n":len(lk),
  "median_LN_IC50":round(float(lk.LN_IC50.median()),3),
  "median_AUC":round(float(lk.AUC.median()),3),
  "vs_WT_IC50":comp(lk.LN_IC50, wt.LN_IC50, "KRASmut lung vs EGFR-WT lung")}
# permutation p for lung IC50
rng=np.random.default_rng(7); x=lung.LN_IC50.values; lab=lung.activating.values
obs=x[lab].mean()-x[~lab].mean()
perm=np.array([ (lambda l: x[l].mean()-x[~l].mean())(rng.permutation(lab)) for _ in range(10000)])
res["lung_permutation_p_10k"]=float((np.sum(np.abs(perm)>=abs(obs))+1)/10001)
json.dump(res, open(f"{O}/osimertinib_stats.json","w"), indent=1)
print(json.dumps(res, indent=1))
print("\nLung mutant lines:")
print(lung[lung.activating][["CELL_LINE_NAME","cancer_type_detail","egfr_group","T790M","LN_IC50","AUC"]].round(3).to_string(index=False))
