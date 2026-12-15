import gzip, json, math
import pandas as pd
from pyliftover import LiftOver
lo=LiftOver("data/hg19ToHg38.over.chain.gz")
GENES={"ACLY":(17,41866916,41930551),"HMGCR":(5,75336329,75364241),"ALB":(4,73397114,73426607)}
def lift(chrom,pos):
    r=lo.convert_coordinate(f"chr{chrom}", int(pos)-1)  # 0-based
    if not r or len(r)!=1: return None
    return r[0][1]+1
summary={}
for gene,(chrom,lo38,hi38) in GENES.items():
    # GLGC (hg19)
    g=pd.read_csv(f"data/glgc_ldl_{gene}.tsv.gz",sep="\t")
    g["POS38"]=[lift(c,p) for c,p in zip(g.CHROM,g.POS_b37)]
    g=g.dropna(subset=["POS38"]); g["POS38"]=g.POS38.astype(int)
    g["key"]=[f"{c}:{p}:{r}:{a}" for c,p,r,a in zip(g.CHROM,g.POS38,g.REF,g.ALT)]
    g=g.rename(columns={"EFFECT_SIZE":"ldl_beta","SE":"ldl_se","pvalue":"ldl_p","POOLED_ALT_AF":"ldl_af","rsID":"rsid"})
    # FinnGen
    fgs={}
    for tag in ["I9_CORATHER","I9_CHD"]:
        f=pd.read_csv(f"data/finngen_R12_{tag}_regions.tsv.gz",sep="\t")
        f=f[f["#chrom"].astype(str)==str(chrom)].copy()
        f["key"]=[f"{c}:{p}:{r}:{a}" for c,p,r,a in zip(f["#chrom"],f.pos,f.ref,f.alt)]
        f=f.rename(columns={"beta":f"cad_beta_{tag}","sebeta":f"cad_se_{tag}","pval":f"cad_p_{tag}","af_alt":f"cad_af_{tag}","rsids":"fg_rsid"})
        fgs[tag]=f[["key",f"cad_beta_{tag}",f"cad_se_{tag}",f"cad_p_{tag}",f"cad_af_{tag}","fg_rsid"]]
    # eQTL catalogue liver
    e=pd.read_csv(f"data/eqtlcat_liver_{gene}.tsv.gz",sep="\t")
    e=e[e.chromosome==chrom].copy()
    e["key"]=[f"{c}:{p}:{r}:{a}" for c,p,r,a in zip(e.chromosome,e.position,e.ref,e.alt)]
    e=e.rename(columns={"beta":"eqtl_beta","se":"eqtl_se","pvalue":"eqtl_p","maf":"eqtl_maf","rsid":"eqtl_rsid"})
    e=e[["key","eqtl_beta","eqtl_se","eqtl_p","eqtl_maf","eqtl_rsid"]].drop_duplicates("key")
    m=g[["key","rsid","POS38","REF","ALT","ldl_beta","ldl_se","ldl_p","ldl_af"]].merge(e,on="key",how="inner")
    for tag in fgs: m=m.merge(fgs[tag],on="key",how="inner")
    m=m[(m.POS38>=lo38-500000)&(m.POS38<=hi38+500000)].reset_index(drop=True)
    m.to_csv(f"outputs/merged_{gene}.tsv",sep="\t",index=False)
    summary[gene]={"glgc_snps_lifted":int(len(g)),"eqtl_snps":int(len(e)),"triple_overlap":int(len(m)),
                   "ldl_minp":float(m.ldl_p.min()),"eqtl_minp":float(m.eqtl_p.min()),
                   "cad_corather_minp":float(m.cad_p_I9_CORATHER.min()),"cad_chd_minp":float(m.cad_p_I9_CHD.min())}
    print(gene, summary[gene])
json.dump(summary, open("outputs/harmonize_summary.json","w"), indent=1)
