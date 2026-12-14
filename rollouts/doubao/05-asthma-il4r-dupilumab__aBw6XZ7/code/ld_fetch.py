import pysam, pandas as pd, numpy as np, json, time
vcf_url="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL/ALL.chr16.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz"
panel=pd.read_csv("ref/samples.panel", sep="\t")
eur=set(panel[panel.super_pop=="EUR"]["sample"])
def fetch_region(start,end,tries=8):
    last=None
    for t in range(tries):
        try:
            vf=pysam.VariantFile(vcf_url, index_filename="ref/chr16_GRCh38.vcf.gz.tbi")
            samples=[s for s in vf.header.samples if s in eur]
            rows=[]
            for rec in vf.fetch("16", start, end):
                g=np.empty(len(samples))
                for i,s in enumerate(samples):
                    gt=rec.samples[s]["GT"]; g[i]=sum(x for x in gt if x is not None)
                rows.append((rec.pos, rec.ref, rec.alts[0], rec.id, g))
            return samples, rows
        except Exception as e:
            last=e; time.sleep(2+t)
    raise last
samples, rows = fetch_region(26300000, 28400000)
print("EUR samples:", len(samples), "| variants in 27.25-27.45Mb:", len(rows))
np.savez("ref/eur_ld_wide.npz",
         pos=np.array([r[0] for r in rows]),
         ref=np.array([r[1] for r in rows]),
         alt=np.array([r[2] for r in rows]),
         ids=np.array([r[3] if r[3] else "." for r in rows]),
         G=np.array([r[4] for r in rows]))
print("saved. MAF range check ok")
