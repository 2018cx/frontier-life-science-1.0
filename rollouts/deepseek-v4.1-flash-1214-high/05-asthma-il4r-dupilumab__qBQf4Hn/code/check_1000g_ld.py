import pysam, pandas as pd, numpy as np
VCF='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/CCDG_14151_B01_GRM_WGS_2020-08-05_chr16.filtered.shapeit2-duohmm-phased.vcf.gz'
variants=[(27325106,'G','A'),(27285369,'T','C'),(27358181,'A','G'),(27354975,'T','C'),(27378786,'C','T')]
panel=pd.read_csv('/app/analysis/data/1000G_samples.panel',sep='\t')
eur=set(panel.loc[panel.super_pop=='EUR','sample'])
vf=pysam.VariantFile(VCF)
idx=[i for i,s in enumerate(vf.header.samples) if s in eur]
dos=[]
found=[]
for pos,a,b in variants:
 rec=None
 for r in vf.fetch('chr16',pos-1,pos):
  if r.pos==pos and set(r.alleles[1:])&{a,b} and set([r.ref,r.alts[0]])==set([a,b]): rec=r;break
 if rec is None: raise SystemExit(f'not found {pos} {a} {b}')
 alleles=list(rec.alleles); d=np.zeros(len(idx))
 for j,i in enumerate(idx):
  gt=rec.samples[vf.header.samples[i]]['GT']; d[j]=sum(1 for x in gt if x==1)
 # genotype dosage of ALT in current VCF; allele orientation does not affect r2
 dos.append(d);found.append((rec.id,rec.pos,rec.ref,rec.alts,rec.qual))
D=np.array(dos); R=np.corrcoef(D); R2=R*R
print('EUR samples',len(idx));print('found',found);print(R2)
np.savetxt('/app/analysis/results/1000G_EUR_ld_r2_selected.tsv',R2,delimiter='\t',fmt='%.6f')
