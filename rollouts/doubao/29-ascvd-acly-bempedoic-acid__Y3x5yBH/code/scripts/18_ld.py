import pysam, pandas as pd, numpy as np, json, time
panel=pd.read_csv("data/1kg_panel.tsv",sep="\t")
eur=set(panel[panel.super_pop=="EUR"]["sample"])
print("EUR samples:",len(eur))
VCFS={17:"https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr17.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
      5:"https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr5.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
      4:"https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr4.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"}
WINDOW={17:(41366916,42430551),5:(74836329,75864241),4:(72897114,73926607)}
def dosages(chrom, wanted):
    vf=pysam.VariantFile(VCFS[chrom])
    samples=[s for s in vf.header.samples if s in eur]
    lo,hi=WINDOW[chrom]
    M={}
    for rec in vf.fetch(str(chrom),lo,hi):
        if len(rec.alleles)!=2: continue
        ref,alt=rec.alleles
        key1=f"{chrom}:{rec.pos}:{ref}:{alt}"; key2=f"{chrom}:{rec.pos}:{alt}:{ref}"
        if key1 not in wanted and key2 not in wanted: continue
        d=np.array([sum(rec.samples[s]["GT"]) for s in samples],dtype=float)
        if key2 in wanted: d=2-d; key=key2
        else: key=key1
        M[key]=d
    return M
store={}
for gene in ["ACLY","HMGCR","ALB"]:
    df=pd.read_csv(f"outputs/merged_{gene}.tsv",sep="\t")
    chrom=int(df.key.iloc[0].split(":")[0])
    wanted=set(df.key)
    for t in range(5):
        try:
            M=dosages(chrom,wanted); break
        except Exception as e:
            print("retry",gene,repr(e)[:80]); time.sleep(4)
    print(gene,"genotypes recovered:",len(M),"/",len(wanted))
    # save as npz
    keys=list(M); mat=np.vstack([M[k] for k in keys])
    np.savez_compressed(f"data/ld1kg_{gene}.npz",keys=np.array(keys),mat=mat)
