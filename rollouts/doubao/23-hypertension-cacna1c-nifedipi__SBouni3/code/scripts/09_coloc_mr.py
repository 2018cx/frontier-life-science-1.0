import pandas as pd, numpy as np
from scipy import stats

P1=P2=1e-4; P12=1e-5
def log_abf(beta,se,W):
    V=se**2; z=beta/se
    return 0.5*(np.log(V/(V+W)) + z*z*W/(V+W))

def coloc(d1,d2,W=0.15**2,p1=P1,p2=P2,p12=P12):
    l1=log_abf(d1.beta.values,d1.se.values,W)
    l2=log_abf(d2.beta.values,d2.se.values,W)
    l1=l1-l1.max(); l2=l2-l2.max()
    s1=np.exp(l1).sum(); s2=np.exp(l2).sum(); s12=np.exp(l1+l2).sum()
    H0=1.0
    H1=p1*s1; H2=p2*s2; H3=p1*p2*s1*s2; H4=p12*s12
    tot=H0+H1+H2+H3+H4
    pp={"PP.H0":H0/tot,"PP.H1":H1/tot,"PP.H2":H2/tot,"PP.H3":H3/tot,"PP.H4.abf":H4/tot,
        "n_snps":len(d1)}
    return pp

def load_eqtl(path):
    d=pd.read_csv(path,sep="\t")
    d.columns=["variant","r2","pvalue","mtobj","gene","maf","gene_id","median_tpm",
               "beta","se","an","ac","chrom","position","ref","alt","type","rsid"]
    d=d[d.type=="SNP"].copy()
    d["key"]=d.chrom.astype(str)+":"+d.position.astype(str)+":"+d.ref+":"+d.alt
    return d[["key","position","ref","alt","beta","se","pvalue","maf","rsid"]]

def load_fg(path):
    d=pd.read_csv(path,sep="\t",names=["chrom","pos","ref","alt","rsids","nearest_genes",
        "pval","mlogp","beta","sebeta","af_alt","af_alt_cases","af_alt_controls"])
    d["key"]=d.chrom.astype(str)+":"+d.pos.astype(str)+":"+d.ref+":"+d.alt
    return d[["key","pos","beta","sebeta","pval","af_alt","rsids"]].rename(
        columns={"pos":"position","sebeta":"se"})

eq={t:load_eqtl(f"/app/analysis/eqtl/{t}_chr12_1p95_2p45.tsv")
    for t in ["Artery_Tibial","Artery_Aorta"]}
endpoints=["I9_HYPTENS","I9_HYPTENSESS","I9_HYPTENC"]
import os
if os.path.exists("/app/analysis/finngen/RX_ANTIHYP_chr12_region.tsv"):
    endpoints.append("RX_ANTIHYP")
fg={e:load_fg(f"/app/analysis/finngen/{e}_chr12_region.tsv" if e!="I9_HYPTENC"
              else "/app/analysis/finngen/hypertenc_chr12_region.tsv") for e in endpoints}

rows=[]
for t,ed in eq.items():
    for e,fd in fg.items():
        m=ed.merge(fd,on="key",suffixes=("_eqtl","_gwas")).dropna()
        m=m[(m.se_eqtl>0)&(m.se_gwas>0)&(m.af_alt>0)].copy()
        if len(m)<50:
            print("skip",t,e,"n=",len(m)); continue
        d1=m.rename(columns={"beta_eqtl":"beta","se_eqtl":"se"})
        d2=m.rename(columns={"beta_gwas":"beta","se_gwas":"se"})
        pp=coloc(d1,d2)
        pp.update(tissue=t,endpoint=e)
        for W in (0.1**2,0.2**2):
            pp[f"PPH4_W{round(W**0.5,2)}"]=coloc(d1,d2,W=W)["PP.H4.abf"]
        rows.append(pp)
res=pd.DataFrame(rows)
cols=["tissue","endpoint","n_snps","PP.H0","PP.H1","PP.H2","PP.H3","PP.H4.abf","PPH4_W0.1","PPH4_W0.2"]
res[cols]=res[cols].round(4)
res.to_csv("/app/analysis/tables/coloc_results.tsv",sep="\t",index=False)
print(res[cols].to_string(index=False))

# ---- cis-MR: Wald ratios at GTEx independent lead eQTLs ----
leads={"Artery_Tibial":[("rs2283275",2075394,"C","T"),("rs11062078",2026321,"C","T")],
       "Artery_Aorta":[("rs1544502",2329644,"G","A")]}
mr=[]
for t,lst in leads.items():
    ed=eq[t]
    for rs,pos,ref,alt in lst:
        key=f"12:{pos}:{ref}:{alt}"
        er=ed[ed.key==key]
        if not len(er): continue
        be,see=float(er.beta.iloc[0]),float(er.se.iloc[0])
        for e,fd in fg.items():
            gr=fd[fd.key==key]
            if not len(gr): continue
            bg,seg=float(gr.beta.iloc[0]),float(gr.se.iloc[0])
            ratio=bg/be; se_ratio=seg/abs(be)
            z=ratio/se_ratio; p=2*stats.norm.sf(abs(z))
            mr.append(dict(tissue=t,rsid=rs,eqtl_beta=round(be,4),eqtl_se=round(see,4),
                           endpoint=e,gwas_beta=round(bg,4),gwas_se=round(seg,4),
                           wald_ratio=round(ratio,4),se=round(se_ratio,4),p=round(p,4)))
mr=pd.DataFrame(mr)
mr.to_csv("/app/analysis/tables/cis_mr_wald.tsv",sep="\t",index=False)
print("\n",mr.to_string(index=False))
# IVW for tibial two instruments per endpoint (small-sample, report only)
for e in endpoints:
    sub=mr[(mr.tissue=="Artery_Tibial")&(mr.endpoint==e)]
    if len(sub)==2:
        b=sub.wald_ratio.values; s=sub.se.values; w=1/s**2
        ivw=(w*b).sum()/w.sum(); se=(1/w.sum())**0.5
        print(f"IVW(tibial, {e})={ivw:.4f} se={se:.4f} p={2*stats.norm.sf(abs(ivw/se)):.4f}")
