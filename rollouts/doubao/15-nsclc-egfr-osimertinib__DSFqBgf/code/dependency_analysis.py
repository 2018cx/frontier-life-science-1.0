import json, re, warnings
import numpy as np, pandas as pd
from scipy import stats
warnings.filterwarnings("ignore")
D="/app/analysis/data"; O="/app/analysis/out"
LUAD_TYPES = ["Lung Adenocarcinoma","Bronchiolo-Alveolar Lung Carcinoma","Papillary Lung Adenocarcinoma"]

ml = pd.read_csv(f"{D}/model_list.csv.gz")
lung = ml[(ml.tissue=="Lung") & (ml.crispr_ko_data==True)].copy()

# ---------- genotypes from raw calls ----------
egfr = pd.read_csv(f"{D}/egfr_mutations_raw.csv")
kras = pd.read_csv(f"{D}/kras_mutations_raw.csv")
eg = egfr[(egfr.coding=="t") & egfr.protein_mutation.notna() & ~egfr.protein_mutation.isin(["-","p.?"])]
kr = kras[(kras.coding=="t") & kras.protein_mutation.notna() & ~kras.protein_mutation.isin(["-","p.?"])]
ex19_pat = re.compile(r"74[6-9]|75[0-3]")
def egfr_status(events):
    has_l858r = bool((events.protein_mutation=="p.L858R").any())
    has_ex19  = bool(((events["type"]=="deletion") & events.protein_mutation.str.contains("del") &
                      events.protein_mutation.str.contains(ex19_pat)).any())
    has_t790m = bool((events.protein_mutation=="p.T790M").any())
    return has_l858r, has_ex19, has_t790m
geno={}
for mid, sub in eg.groupby("model_id"): geno[mid]=egfr_status(sub)
kras_mut=set()
for mid,sub in kr.groupby("model_id"):
    if sub.protein_mutation.str.contains(r"p\.(G12|G13|Q61|A146)").any(): kras_mut.add(mid)
any_egfr_event=set(eg.model_id)

rows=[]
for _,m in lung.iterrows():
    mid=m.model_id
    l,e,t = geno.get(mid,(False,False,False))
    if e or l: grp="EGFR_ex19del" if e else "EGFR_L858R"
    elif mid in any_egfr_event: grp="EGFR_other"
    else: grp="EGFR_WT"
    rows.append({"model_id":mid,"model_name":m.model_name,"subtype":m.cancer_type_detail,
                 "in_LUAD_spectrum":m.cancer_type_detail in LUAD_TYPES,
                 "group":grp,"L858R":l,"ex19del":e,"T790M":t,"KRAS_mut":mid in kras_mut})
g=pd.DataFrame(rows)
g["activating"]=g.group.isin(["EGFR_ex19del","EGFR_L858R"])
g.to_csv(f"{O}/lung_genotype_table.csv", index=False)
print("All-lung CRISPR panel n =", len(g)); print(g.group.value_counts().to_dict())
print(g[g.activating][["model_id","model_name","subtype","group","T790M"]].to_string(index=False))

# ---------- fitness matrices ----------
def load_matrix(fname):
    meta=pd.read_csv(f"{D}/{fname}",sep="\t",nrows=4,header=None)
    model_ids=meta.iloc[1,3:].tolist(); source=meta.iloc[2,3:].tolist(); qc=meta.iloc[3,3:].tolist()
    df=pd.read_csv(f"{D}/{fname}",sep="\t",header=4).rename(columns={lambda c:True:"gene_id"})
    df=df.rename(columns={df.columns[0]:"gene_id",df.columns[1]:"symbol"})
    valcols=list(df.columns[3:])
    prof=pd.DataFrame({"model_id":model_ids,"source":source,"qc":qc,"col":valcols})
    return df, prof[prof.qc=="TRUE"].reset_index(drop=True)
fc,prof=load_matrix("Project_score_combined_Sanger_v2_Broad_21Q2_fitness_scores_fold_change_values_20250624.tsv")
bf,prof_bf=load_matrix("Project_score_combined_Sanger_v2_Broad_21Q2_fitness_scores_bayesian_factors_20250624.tsv")
bn,prof_bn=load_matrix("Project_score_combined_Sanger_v2_Broad_21Q2_fitness_scores_binary_matrix_20250624.tsv")
print("\nQC profiles:", len(prof), "| sources:", prof.source.value_counts().to_dict())

panel=g.model_id.tolist(); pp=prof[prof.model_id.isin(panel)]
def model_mean(mat,pdf,symbol,src=None):
    p2=pdf if src is None else pdf[pdf.source==src]
    row=mat[mat.symbol==symbol]
    if len(row)==0 or len(p2)==0: return pd.Series(dtype=float)
    vals=pd.to_numeric(row.iloc[0][p2.col.tolist()],errors="coerce")
    return pd.Series(vals.values,index=p2.model_id.values).groupby(level=0).mean()

g["EGFR_FC"]=g.model_id.map(model_mean(fc,pp,"EGFR"))
g["EGFR_BF"]=g.model_id.map(model_mean(bf,prof_bf[prof_bf.model_id.isin(panel)],"EGFR"))
g["EGFR_essential"]=g.model_id.map(model_mean(bn,prof_bn[prof_bn.model_id.isin(panel)],"EGFR"))
g["KRAS_FC"]=g.model_id.map(model_mean(fc,pp,"KRAS"))

luad_mat=fc[["symbol"]+pp.col.tolist()].set_index("symbol").apply(pd.to_numeric,errors="coerce")
model_mat=luad_mat.T.groupby(pp.model_id.values).mean().T
g["global_meanFC"]=g.model_id.map(model_mat.mean(axis=0))

def cliffs_delta(x,y):
    x=np.asarray(x,float); y=np.asarray(y,float)
    gt=np.sum(x[:,None]>y[None,:]); lt=np.sum(x[:,None]<y[None,:])
    return float((gt-lt)/(len(x)*len(y)))
def block(vals, label):
    s=pd.Series(vals).dropna() if not isinstance(vals,pd.Series) else vals.dropna()
    return s
def compare(df, gene_col, mask_mut, mask_wt, label):
    mut=df[mask_mut][gene_col].dropna(); wt=df[mask_wt][gene_col].dropna()
    if len(mut)<2 or len(wt)<2: return {"label":label,"error":"insufficient n"}
    u,p=stats.mannwhitneyu(mut,wt,alternative="two-sided")
    return {"label":label,"n_mut":len(mut),"n_wt":len(wt),
            "mut_median":round(float(mut.median()),3),"wt_median":round(float(wt.median()),3),
            "mut_IQR":[round(float(mut.quantile(.25)),3),round(float(mut.quantile(.75)),3)],
            "wt_IQR":[round(float(wt.quantile(.25)),3),round(float(wt.quantile(.75)),3)],
            "median_difference":round(float(mut.median()-wt.median()),3),
            "cliffs_delta":round(cliffs_delta(mut,wt),3),"MWU_p":float(p)}
res={}
for panel_name, pmask in [("all_lung",np.ones(len(g),bool)),
                          ("LUAD_spectrum",g.in_LUAD_spectrum.values)]:
    sub=g[pmask]
    mm=sub.activating.values; ww=(sub.group=="EGFR_WT").values
    res[f"{panel_name}_EGFR_FC"]=compare(sub,"EGFR_FC",mm,ww,"EGFR FC activating vs WT")
    res[f"{panel_name}_EGFR_BF"]=compare(sub,"EGFR_BF",mm,ww,"EGFR BF activating vs WT")
    res[f"{panel_name}_KRAS_FC_in_KRASmut"]=compare(sub,"KRAS_FC",sub.KRAS_mut.values,
                                          (~sub.KRAS_mut.values)&(sub.group=="EGFR_WT").values,"KRAS FC KRASmut vs rest")
    res[f"{panel_name}_EGFR_FC_in_KRASmut"]=compare(sub,"EGFR_FC",sub.KRAS_mut.values,
                                          (~sub.KRAS_mut.values)&(sub.group=="EGFR_WT").values,"EGFR FC KRASmut vs EGFR-WT")
    res[f"{panel_name}_group_summary"]={}
    for grp,vv in sub.groupby("group"):
        res[f"{panel_name}_group_summary"][grp]={"n":len(vv),
            "median_EGFR_FC":round(float(vv.EGFR_FC.median()),3),
            "median_EGFR_BF":round(float(vv.EGFR_BF.median()),2),
            "essential_rate":round(float(vv.EGFR_essential.mean()),2),
            "median_global_FC":round(float(vv.global_meanFC.median()),3)}
# controls
rpl8=model_mean(fc,pp,"RPL8"); res["RPL8_panessential_medianFC"]=round(float(rpl8.median()),3)
med=model_mat.median(axis=1); sd=model_mat.std(axis=1)
neg_gene=(med.abs()+sd*0.1).idxmin()
res["negative_control"]={"gene":neg_gene,"median_FC_all_lung":round(float(med[neg_gene]),3),
                         **compare(g.assign(neg=g.model_id.map(model_mean(fc,pp,neg_gene))),"neg",
                                   g.activating.values,(g.group=="EGFR_WT").values,"neg control mut vs WT")}
# genome-wide scan + permutation (all-lung panel)
mut_ids=g[g.activating].model_id.tolist(); wt_ids=g[g.group=="EGFR_WT"].model_id.tolist()
scanmat=model_mat[[c for c in mut_ids+wt_ids if c in model_mat.columns]].dropna()
cd=[]
for i in range(0,scanmat.shape[0],2000):
    m=scanmat.iloc[i:i+2000][mut_ids].values; w=scanmat.iloc[i:i+2000][wt_ids].values
    gt=(m[:,:,None]>w[:,None,:]).sum(axis=(1,2)); lt=(m[:,:,None]<w[:,None,:]).sum(axis=(1,2))
    cd.append((gt-lt)/(m.shape[1]*w.shape[1]))
scan=pd.Series(np.concatenate(cd),index=scanmat.index).sort_values()
res["genome_wide_scan"]={"n_genes":len(scan),
  "EGFR_cliffs_delta":round(float(scan["EGFR"]),3),
  "EGFR_rank_most_negative":int((scan<scan["EGFR"]).sum()+1),
  "top12":[(k,round(float(v),3)) for k,v in scan.head(12).items()]}
rng=np.random.default_rng(42); X=scanmat.T.values; lab=np.array([1]*len(mut_ids)+[0]*len(wt_ids))
xv=X[:,list(scanmat.index).index("EGFR")]; obs=xv[lab==1].mean()-xv[lab==0].mean()
perm=np.array([ (lambda l: xv[l==1].mean()-xv[l==0].mean())(rng.permutation(lab)) for _ in range(10000)])
res["EGFR_permutation_p_10k"]=float((np.sum(np.abs(perm)>=abs(obs))+1)/10001)
# source-stratified replication
rep={}
for src in ["Broad","Sanger"]:
    s=model_mean(fc,pp,"EGFR",src)
    gg=g.set_index("model_id")
    m=s.reindex(gg.index[gg.activating]).dropna(); w=s.reindex(gg.index[gg.group=="EGFR_WT"]).dropna()
    if len(m)>=2 and len(w)>=2:
        u,p=stats.mannwhitneyu(m,w)
        rep[src]={"n_mut":len(m),"n_wt":len(w),"mut_median":round(float(m.median()),3),
                  "wt_median":round(float(w.median()),3),"cliffs_delta":round(cliffs_delta(m,w),3),"p":float(p)}
res["source_stratified_replication"]=rep

g.sort_values(["group","EGFR_FC"]).to_csv(f"{O}/egfr_dependency_per_model.csv",index=False)
json.dump(res,open(f"{O}/dependency_stats.json","w"),indent=1)
print(json.dumps(res,indent=1))
print("\n",g.sort_values(["group","EGFR_FC"])[["model_name","subtype","group","T790M","KRAS_mut","EGFR_FC","EGFR_BF","EGFR_essential"]].round(3).to_string(index=False))
