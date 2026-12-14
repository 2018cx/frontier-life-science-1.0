import json
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from scipy import stats

def msd(v): return (round(float(np.mean(v)),4), round(float(np.std(v,ddof=1)),4), len(v))
def welch(a,b):
    t,p=stats.ttest_ind(a,b,equal_var=False); return round(float(t),3), round(float(p),4)

out={}

# ---------- Workbook A ----------
A="data/wbA_JCI201639.xlsx"
import openpyxl
wb=openpyxl.load_workbook(A, data_only=True)

def grid(sheet):
    ws=wb[sheet]
    return [[c.value for c in row] for row in ws.iter_rows()]

# Fig 1J: rows 786-O / A498 / HKC8; groups of 3 after label col
g=grid("Figure 1")
rows={r[0].strip():r[1:] for r in g if isinstance(r[0],str) and r[0].strip() in ("786-O","A498","HKC8")}
groups=["sgCtrl","THOC2 sg1","THOC2 sg2","ALYREF sg1","ALYREF sg2"]
fig1j={}
for line,vals in rows.items():
    fig1j[line]={}
    ctrl=np.mean(vals[0:3])
    for i,gname in enumerate(groups):
        v=[x for x in vals[3*i:3*i+3] if isinstance(x,(int,float))]
        fig1j[line][gname]={"mean_sd_n":msd(v),"fold_vs_sgCtrl":round(float(np.mean(v)/ctrl),3)}
out["Fig1J_growth_CRISPR_THOCA2_ALYREF"]=fig1j

# Fig 1L: EV (3) vs HIF2a WT (3) per sgRNA row
g=grid("Figure 1")
start=[i for i,r in enumerate(g) if r and isinstance(r[0],str) and "Figure 1L" in r[0]][0]
hdr=g[start+1]; data=g[start+2:start+7]
fig1l={}
for r in data:
    name=r[0].replace("\xa0"," ").strip()
    ev=[x for x in r[1:4] if isinstance(x,(int,float))]; hf=[x for x in r[4:7] if isinstance(x,(int,float))]
    deficit=1-np.mean(ev)
    rescue=(np.mean(hf)-np.mean(ev))/deficit if deficit>0 else None
    fig1l[name]={"EV_mean_sd_n":msd(ev),"HIF2aWT_mean_sd_n":msd(hf),
                 "fold_rescue_HIF2a_vs_EV":round(float(np.mean(hf)/np.mean(ev)),3),
                 "rescue_fraction_of_deficit":round(float(rescue),3) if rescue is not None else None,
                 "welch_t_p":welch(ev,hf)}
out["Fig1L_786O_HIF2a_rescue"]=fig1l

# Fig 3H and 3I: EV / SOCS3 / SOCS3+GFP / SOCS3+HIF2a (4 groups x3)
for panel in ("Figure 3H","Figure 3I"):
    g=grid("Figure 3")
    idx=[i for i,r in enumerate(g) if r and isinstance(r[0],str) and panel in r[0]][0]
    vals=[x for x in g[idx+2] if isinstance(x,(int,float))]
    groups4={"EV":vals[0:3],"SOCS3":vals[3:6],"SOCS3+GFP":vals[6:9],"SOCS3+HIF2a":vals[9:12]}
    ev=np.mean(groups4["EV"]); s3=np.mean(groups4["SOCS3"]); hf=np.mean(groups4["SOCS3+HIF2a"])
    out[panel]={k:msd(v) for k,v in groups4.items()}
    out[panel]["rescue_fraction_(HIF2a-SOCS3)/(EV-SOCS3)"]=round(float((hf-s3)/(ev-s3)),3)
    out[panel]["welch_SOCS3_vs_HIF2a_t_p"]=welch(groups4["SOCS3"],groups4["SOCS3+HIF2a"])

# Fig 3C/3D HIF2a transcript under SOCS3 OE
for panel in ("Figure 3C","Figure 3D"):
    g=grid("Figure 3")
    idx=[i for i,r in enumerate(g) if r and isinstance(r[0],str) and panel in r[0]][0]
    vals=[x for x in g[idx+2] if isinstance(x,(int,float))]
    ev,v_oe=np.mean(vals[0:6]),np.mean(vals[6:12])
    out[panel]={"EV_mean_sd_n":msd(vals[0:6]),"SOCS3OE_mean_sd_n":msd(vals[6:12]),
                "ratio_OE_vs_EV":round(v_oe/ev,3),"welch_t_p":welch(vals[0:6],vals[6:12])}

# Fig 6I: sg3/5/8/9 SOCS3+GFP vs SOCS3+HIF2a
g=grid("FIgure 6")
idx=[i for i,r in enumerate(g) if r and isinstance(r[0],str) and "Figure 6I" in r[0]][0]
hdr=g[idx+1]; sgs=[h.strip() for h in hdr[1:] if isinstance(h,str)]
# rebuild group labels: sgCtrl,sg3,sg5,sg8,sg9 each GFP/HIF2a x3
rows6={r[0].replace("\xa0"," ").strip():r[1:] for r in g[idx+2:idx+4] if r and isinstance(r[0],str)}
fig6i={}
for cond,r in rows6.items():
    vals=[x for x in r if isinstance(x,(int,float))]
    fig6i[cond]={sgs[i]:msd(vals[3*i:3*i+3]) for i in range(5)}
# rescue per sgRNA
gfp=fig6i["SOCS3 + GFP"]; hif=fig6i["SOCS3 + HIF-2α"]
resc={}
for k in sgs:
    gm=gfp[k][0]; hm=hif[k][0]
    resc[k]={"GFP_mean":gm,"HIF2a_mean":hm,"fold_HIF2a_vs_GFP":round(hm/gm,3)}
out["Fig6I"]={"group_stats":fig6i,"per_sgRNA":resc}

# Supp Fig 4N: ctrl / ruxo2 / ruxo5 / PT2977 2uM
g=grid("Supplement Figure 4")
idx=[i for i,r in enumerate(g) if r and isinstance(r[0],str) and "Supplement Figure 4N" in r[0]][0]
vals=[x for x in g[idx+2] if isinstance(x,(int,float))]
out["SuppFig4N_PT2977_belzutifan_arm"]={
  "Ctrl":msd(vals[0:3]),"Ruxo_2uM":msd(vals[3:6]),"Ruxo_5uM":msd(vals[6:9]),"PT2977_2uM":msd(vals[9:12]),
  "PT2977_fold_vs_Ctrl":round(np.mean(vals[9:12])/np.mean(vals[0:3]),3),
  "welch_ctrl_vs_PT2977_t_p":welch(vals[0:3],vals[9:12])}

# Supp Fig 4J: ruxo dose across 3 ccRCC lines
g=grid("Supplement Figure 4")
idx=[i for i,r in enumerate(g) if r and isinstance(r[0],str) and "Supplement Figure 4J" in r[0]][0]
sf4j={}
for r in g[idx+2:idx+5]:
    if not isinstance(r[0],str): continue
    line=r[0].strip(); v=[x for x in r[1:] if isinstance(x,(int,float))]
    sf4j[line]={"0uM":msd(v[0:3]),"2uM":msd(v[3:6]),"5uM":msd(v[6:9]),
                "fold_5uM":round(np.mean(v[6:9])/np.mean(v[0:3]),3)}
out["SuppFig4J_ruxo_ccRCC_lines"]=sf4j

# ---------- Workbook B ----------
wb2=openpyxl.load_workbook("data/wbB_JCI204613.xlsx", data_only=True)
def grid2(sheet):
    return [[c.value for c in row] for row in wb2[sheet].iter_rows()]

# Fig S1B HIF2a KO in T cells
g=grid2("Fig S1B")
# HIF-2a block starts at row labeled HIF-2a
i0=[i for i,r in enumerate(g) if r and r[0]=="HIF-2α"][0]
ko={}
for r in g[i0+1:]:
    if r[1] is None: continue
    donor=r[1].replace("\xa0"," ").strip()
    v=[x for x in r[3:] if isinstance(x,(int,float))]
    nt,kk=v[0:3],v[3:6]
    ko[donor]={"NT_mean":round(np.mean(nt),3),"KO_mean":round(np.mean(kk),3),
               "residual_fraction_KO_over_NT":round(np.mean(kk)/np.mean(nt),3)}
out["wbB_FigS1B_HIF2a_KO_Tcells"]=ko
resids=[v["residual_fraction_KO_over_NT"] for v in ko.values()]
out["wbB_FigS1B_HIF2a_KO_Tcells"]["mean_residual_fraction"]=round(float(np.mean(resids)),3)

# Fig S7B G323E vs WT baseline: control vs belzutifan
g=grid2("Fig S7B")
rows=[r for r in g if isinstance(r[0],int)]
g323e=[{"ctrl":r[1],"belz":r[2]} for r in rows]
wt=[{"ctrl":r[4],"belz":r[5]} for r in rows]
def paired(lst):
    d=[(x["belz"]-x["ctrl"])/x["ctrl"]*100 for x in lst]
    return {"n":len(lst),"mean_pct_change_belz_vs_ctrl":round(float(np.mean(d)),2),
            "per_donor_pct": [round(x,2) for x in d]}
out["wbB_FigS7B"]={"G323E_baseline":paired(g323e),"WT_baseline":paired(wt)}
g=grid2("Fig S7C")
rows=[r for r in g if isinstance(r[0],int)]
out["wbB_FigS7C"]=paired([{"ctrl":r[1],"belz":r[2]} for r in rows])

# Fig S2B target gene modulation (3 reps per group)
g=grid2("Fig S2B")
hdr=g[0]
genes=[hdr[i] for i in range(1,len(hdr),3)]
conds=[r[0].replace("\xa0"," ") for r in g[1:]]
s2b={}
for r in g[1:]:
    cond=r[0].replace("\xa0"," ")
    s2b[cond]={}
    for k,gene in enumerate(genes):
        v=[x for x in r[1+3*k:4+3*k] if isinstance(x,(int,float))]
        s2b[cond][gene]=msd(v)
# fold vs matching DMSO for key targets
folds={}
for gene in genes:
    for env in ("Normoxia","Hypoxia"):
        d=s2b[f"{env} DMSO"][gene][0]
        folds[f"{env}_{gene}"]={
            "Belzutifan_vs_DMSO": round(s2b[f"{env} Belzutifan"][gene][0]/d,3),
            "PT2399_vs_DMSO": round(s2b[f"{env} PT2399"][gene][0]/d,3)}
out["wbB_FigS2B_target_genes"]={"means":s2b,"folds_vs_DMSO":folds}

# Fig 2B T cell proliferation: average donor-level control/belz/PT2399 (CD4 & CD8, healthy)
g=grid2("Fig 2B ")
vals=[]
for r in g[2:7]+g[8:13]:
    v=[x for x in r[2:6] if isinstance(x,(int,float))]
    if len(v)==4: vals.append(v)
arr=np.array(vals)
out["wbB_Fig2B_Tcell_prolif_healthy"]={
  "Control_mean":round(arr[:,0].mean(),3),"Tacrolimus_mean":round(arr[:,1].mean(),3),
  "Belzutifan_mean":round(arr[:,2].mean(),3),"PT2399_mean":round(arr[:,3].mean(),3),
  "belz_fold_vs_control":round(arr[:,2].mean()/arr[:,0].mean(),3),
  "tac_fold_vs_control":round(arr[:,1].mean()/arr[:,0].mean(),3)}

json.dump(out, open("data/workbook_stats.json","w"), indent=1)
print(json.dumps(out, indent=1))
