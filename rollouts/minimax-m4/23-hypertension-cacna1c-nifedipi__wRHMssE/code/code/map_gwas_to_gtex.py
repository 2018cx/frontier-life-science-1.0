#!/usr/bin/env python3
"""Map GRCh37 GWAS SNPs to GRCh38 GTEx variant IDs using UCSC chain + reference sequence."""
import sys, pandas as pd, json
sys.path.insert(0,'/app/analysis/data/pyliftover-0.4.1')
from pyliftover import LiftOver
root='/app/analysis/data/'
lo=LiftOver(root+'hg19ToHg38.over.chain.gz')
seq=json.load(open(root+'ucsc_hg38_chr12_900k_3900k.json'))['dna'].upper()
seq_start=900000
comp=str.maketrans('ACGT','TGCA')
names=['MarkerName','Allele1','Allele2','Freq1','Effect','StdErr','P','TotalSampleSize','N_effective']
allrows=[]
for trait in ['SBP','DBP','PP']:
 p=root+f'gwas_CACNA1C_{trait}_hg19.tsv'; first=open(p).readline().split()[0]
 d=pd.read_csv(p,sep=r'\s+',header=0 if first=='MarkerName' else None,names=None if first=='MarkerName' else names)
 d['trait']=trait; d['pos19']=d.MarkerName.str.split(':').str[1].astype(int)
 allrows.append(d)
df=pd.concat(allrows,ignore_index=True)
out=[]; failed=[]
for pos19,g in df.groupby('pos19'):
 m=lo.convert_coordinate('chr12',pos19)
 if len(m)!=1 or m[0][0]!='chr12' or m[0][2]!='+':
  failed.append((pos19,m)); continue
 pos38=int(m[0][1]); ref=seq[pos38-seq_start-1]
 a1=g.Allele1.iloc[0].upper(); a2=g.Allele2.iloc[0].upper()
 if ref in (a1,a2):
  alleles=(a1,a2)
 elif ref.translate(comp) in (a1,a2):
  alleles=(a1.translate(comp),a2.translate(comp))
 else:
  failed.append((pos19,'allele mismatch',ref,a1,a2)); continue
 alt=alleles[0] if alleles[1]==ref else alleles[1]
 out.append({'pos19':pos19,'pos38':pos38,'ref38':ref,'alt38':alt,'gtex_variant_id':f'chr12_{pos38}_{ref}_{alt}_b38'})
mapdf=pd.DataFrame(out).drop_duplicates()
mapdf.to_csv(root+'gwas_CACNA1C_gtex_variant_map.tsv',sep='\t',index=False)
print('unique GWAS positions',df.pos19.nunique(),'mapped',len(mapdf),'failed',len(failed))
print('known checks')
print(mapdf[mapdf.pos19.isin([2434419,2521579,2436837,2438810,2184560])].to_string(index=False))
print('failures',failed[:20])
