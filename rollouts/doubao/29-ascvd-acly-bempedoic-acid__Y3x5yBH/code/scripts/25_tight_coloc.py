import pandas as pd, numpy as np, json
from scipy.special import logsumexp
P1,P2,P12=1e-4,1e-4,1e-5
def labf(beta,se,W):
    V=se**2; z=beta/np.sqrt(V); r=W/(V+W); return 0.5*(np.log(1-r)+z*z*r)
def coloc(d,b1,s1,b2,s2,W1,W2):
    d=d.dropna(subset=[b1,s1,b2,s2])
    l1=labf(d[b1].values,d[s1].values,W1); l2=labf(d[b2].values,d[s2].values,W2)
    ls=[0,np.log(P1)+logsumexp(l1),np.log(P2)+logsumexp(l2),
        np.log(P1)+np.log(P2)+logsumexp(l1+l2),np.log(P12)+logsumexp(l1+l2)]
    pp=np.exp(ls-logsumexp(ls)); h4w=np.exp(l1+l2-logsumexp(l1+l2))
    top=d.iloc[int(np.argmax(h4w))]
    return dict(H0=round(pp[0],3),H1=round(pp[1],3),H2=round(pp[2],3),H3=round(pp[3],3),H4=round(pp[4],3),
               top=top.key,top_rsid=str(top.rsid))
REG={"ACLY":(41866916,41930551),"HMGCR":(75336329,75364241),"ALB":(73397114,73426607)}
Wq=0.15**2; Wcc=0.2**2
out={}
for gene,(glo,ghi) in REG.items():
    df=pd.read_csv(f"outputs/merged_{gene}.tsv",sep="\t")
    pos=df.key.str.split(":",expand=True)[1].astype(int)
    for width in [100000,250000]:
        sub=df[(pos>=glo-width)&(pos<=ghi+width)&(df.REF.str.len()==1)&(df.ALT.str.len()==1)]
        r={"n":len(sub),
           "eQTL_LDL":coloc(sub,"eqtl_beta","eqtl_se","ldl_beta","ldl_se",Wq,Wq),
           "eQTL_CADcor":coloc(sub,"eqtl_beta","eqtl_se","cad_beta_I9_CORATHER","cad_se_I9_CORATHER",Wq,Wcc),
           "LDL_CADcor":coloc(sub,"ldl_beta","ldl_se","cad_beta_I9_CORATHER","cad_se_I9_CORATHER",Wq,Wcc),
           "LDL_CADchd":coloc(sub,"ldl_beta","ldl_se","cad_beta_I9_CHD","cad_se_I9_CHD",Wq,Wcc)}
        out[f"{gene}_pm{width//1000}kb"]=r
        print("====",gene,f"+/-{width//1000}kb n={len(sub)}")
        for k in ["eQTL_LDL","eQTL_CADcor","LDL_CADcor","LDL_CADchd"]:
            print(f"  {k:12s} H4={r[k]['H4']:.3f} H3={r[k]['H3']:.3f} H2={r[k]['H2']:.3f} H1={r[k]['H1']:.3f} top={r[k]['top_rsid']}")
json.dump(out, open("outputs/coloc_tight.json","w"), indent=1)
