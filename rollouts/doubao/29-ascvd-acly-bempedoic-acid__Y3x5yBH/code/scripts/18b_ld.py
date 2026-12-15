import pysam, pandas as pd, numpy as np, time
from pyliftover import LiftOver
lo=LiftOver("data/hg38ToHg19.over.chain.gz")
panel=pd.read_csv("data/1kg_panel.tsv",sep="\t"); eur=set(panel[panel.super_pop=="EUR"]["sample"])
VCFS={17:"https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr17.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
      5:"https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr5.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
      4:"https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr4.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"}
def down(chrom,pos):
    r=lo.convert_coordinate(f"chr{chrom}",pos-1)
    return None if not r or len(r)!=1 else r[0][1]+1
for gene in ["ACLY","HMGCR","ALB"]:
    df=pd.read_csv(f"outputs/merged_{gene}.tsv",sep="\t")
    chrom=int(df.key.iloc[0].split(":")[0])
    wanted={}
    for k in df.key:
        c,p,ref,alt=k.split(":"); p19=down(chrom,int(p))
        if p19: wanted[f"{chrom}:{p19}:{ref}:{alt}"]=k
    p19=[int(k.split(":")[1]) for k in wanted]
    lo19,hi19=min(p19)-2000,max(p19)+2000
    vf=pysam.VariantFile(VCFS[chrom]); samples=[s for s in vf.header.samples if s in eur]
    M={}
    for t in range(6):
        try:
            for rec in vf.fetch(str(chrom),lo19,hi19):
                if len(rec.alleles)!=2: continue
                ref,alt=rec.alleles
                k1=f"{chrom}:{rec.pos}:{ref}:{alt}"; k2=f"{chrom}:{rec.pos}:{alt}:{ref}"
                if k1 in wanted or k2 in wanted:
                    d=np.array([sum(rec.samples[s]["GT"]) for s in samples],dtype=float)
                    if k2 in wanted: d=2-d; M[wanted[k2]]=d
                    else: M[wanted[k1]]=d
            break
        except Exception as e:
            print("retry",gene,repr(e)[:90]); time.sleep(5)
    print(gene,"recovered",len(M),"/",len(df),"wanted; EUR n=",len(samples))
    keys=list(M); np.savez_compressed(f"data/ld1kg_{gene}.npz",keys=np.array(keys),mat=np.vstack([M[k] for k in keys]))
