#!/usr/bin/env python3
import hashlib,os
files=[
('/app/analysis/data/Evangelou_30224653_SBP.txt.gz','GWAS Catalog GCST006624 summary statistics'),
('/app/analysis/data/Evangelou_30224653_DBP.txt.gz','GWAS Catalog GCST006630 summary statistics'),
('/app/analysis/data/Evangelou_30224653_PP.txt.gz','GWAS Catalog GCST006629 summary statistics'),
('/app/analysis/data/GCST90018752_buildGRCh37.tsv.gz','East Asian SBP summary statistics'),
('/app/analysis/data/GCST90038604_buildGRCh37.tsv','UKB hypertension summary statistics'),
('/app/analysis/data/GCST90077645_buildGRCh38.tsv.gz','UKB exome hypertension summary statistics'),
('/app/analysis/data/Artery_Aorta_Analysis_cis-eQTLs.txt.gz','GTEx v6 aorta all cis-eQTL associations'),
('/app/analysis/data/gtex_v6_aorta_CACNA1C_all_associations.tsv','Extracted GTEx v6 CACNA1C associations'),
('/app/analysis/data/6JP5.cif','Rabbit Cav1.1 nifedipine cryo-EM coordinates'),
('/app/analysis/data/8HMB.cif','Human Cav1.2 benidipine cryo-EM coordinates'),
('/app/analysis/data/8HLP.cif','Human Cav1.2 apo cryo-EM coordinates'),
('/app/analysis/data/5GJV.cif','Rabbit Cav1.1 apo coordinates'),
('/app/analysis/data/pubchem_4485_2d.sdf','PubChem nifedipine structure'),
('/app/analysis/data/C5U_ideal.sdf','RCSB C5U ligand structure'),
('/app/analysis/data/GSE270406_NIF_DMSO_RSEM.genes.ExpectedCounts.csv.gz','Human cardiac organoid nifedipine RNA-seq counts'),
('/app/analysis/data/pcbi1005376_s004/Data_Ion_Channels/ICY_nonif.txt','Aplysia L-type current traces, control'),
('/app/analysis/data/pcbi1005376_s004/Data_Ion_Channels/ICY_100nMnif.txt','Aplysia L-type current traces, 100 nM nifedipine'),
('/app/analysis/data/pcbi1005376_s004/Data_Ion_Channels/ICY_1uMnif.txt','Aplysia L-type current traces, 1 uM nifedipine'),
('/app/analysis/data/figshare_14984691_thesis.pdf','Rat Cav1.2 patch-clamp thesis and figures'),
('/app/analysis/data/figshare_32485287_main.pdf','Human internal mammary artery SMC calcium imaging article'),
('/app/analysis/data/impc_Cacna1c_statistical_results.json','IMPC Cacna1c statistical results'),
('/app/analysis/data/gnomad.v4.0.constraint_metrics.tsv','gnomAD v4 constraint metrics')]
with open('/app/analysis/results/manifest.tsv','w') as w:
 w.write('path\tbytes\tsha256\tpurpose\n')
 for p,purpose in files:
  h=hashlib.sha256()
  with open(p,'rb') as f:
   for b in iter(lambda:f.read(1<<20),b''): h.update(b)
  w.write(f'{p}\t{os.path.getsize(p)}\t{h.hexdigest()}\t{purpose}\n')
print(open('/app/analysis/results/manifest.tsv').read())
