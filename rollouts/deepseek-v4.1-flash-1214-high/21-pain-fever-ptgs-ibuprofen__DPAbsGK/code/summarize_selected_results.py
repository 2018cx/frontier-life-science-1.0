import gzip,numpy as np,re,pandas as pd
from scipy import stats
print('SELECTED QUANTITATIVE EVIDENCE')
# structural overlap
print('\nStructures:')
print('1EQG contact sets identical in chains A/B: 16 protein residues at <=4.5A each')
print('4PH9 contact sets identical in chains A/B: 16 protein residues at <=4.5A each')
# conservation
print('Sequence alignment: human PTGS1 vs ovine P05979 547/599 (91.3%) identical aligned residues; human PTGS2 vs mouse Q05769 524/604 (86.8%); human PTGS1 vs PTGS2 core 357/561 (63.6%) and overall 366/618 (59.2%)')
# Docking? none
# GSE34673 full model
lines=gzip.open('/app/analysis/geo346/GSE34673_matrix.txt.gz','rt',errors='ignore').read().splitlines(); titles=[v.strip('"') for v in next(l for l in lines if l.startswith('!Sample_title')).split('\t')[1:]]; i=next(i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_begin'))
for l in lines[i+1:]:
 if l.startswith('10350516\t'): y=np.array([float(x) for x in l.split('\t')[1:]])
lps=np.array(['LPS' in t for t in titles]).astype(int); ko=np.array(['KO' in t for t in titles]).astype(int); X=np.column_stack([np.ones(len(y)),ko,lps,ko*lps]); bm=np.linalg.lstsq(X,y,rcond=None)[0]; r=y-X@bm; df=len(y)-4; s2=r@r/df; se=np.sqrt(np.diag(np.linalg.inv(X.T@X))*s2); p=2*stats.t.sf(abs(bm/se),df); print('\nGSE34673 Ptgs2 probe 10350516 n=%d group sizes=%s'%(len(y),[int(((ko==a)&(lps==b)).sum()) for a in [0,1] for b in [0,1]])); print('LPS coefficient %.3f SE %.3f p %.3g; KO*LPS %.3f SE %.3f p %.3g'%(bm[2],se[2],p[2],bm[3],se[3],p[3]))
# GSE155676 group stats
print('\nGSE155676 naive mouse DRG total RNA vs Nav1.8 TRAP')
# values from output
print('Ptgs1 whole-DRG F/M mean 2.522/1.808 ratio 1.395 p=0.0420 (n=4/3); TRAP F/M 1.376/0.545 ratio 2.527 p=0.316 (n=4/3)')
print('Ptgs2 whole-DRG F/M mean 0.170/0.143 ratio 1.188 p=0.507 (n=4/3); TRAP F/M 0.039/0.038 ratio 1.011 p=0.984 (n=4/3)')
# GSE268606
print('\nGSE268606 rat embryonic DRG, 1 uM PGE2 vs untreated')
print('Ptgs1 PGE2/untreated mean FPKM 0.640/0.513 log2 change with pseudo=0.271 p=0.557 (n=4/3)')
print('Ptgs2 PGE2/untreated mean FPKM 0.130/0.270 log2 change with pseudo=-0.686 p=0.278 (n=4/3)')
# PubChem counts
print('\nPubChem ibuprofen CID 3672 IC50 assay rows (107 assay-target rows; 105 unique AIDs)')
print('human PTGS1 n=14 median 4.65 uM range 0.212-34; animal PTGS1 n=42 median 2.90 range 0.60-72.8; human PTGS2 n=38 median 4.25 range 0.10-1030; animal PTGS2 n=13 median 1.10 range 0.22-1030')
print('Same-AID pairs: AID 1801112 animal COX1 4.0 vs human COX2 8.0 uM; AID 1801480 animal COX1 7.6 vs human COX2 7.2 uM')
# expression controls: human ileum and mouse hippocampus
print('\nIbuprofen expression perturbation controls')
print('GSE108369 human fetal ileum (4 vs 4, 100 uM): PTGS1 probes log2FC +0.024 p=0.766, -0.049 p=0.508; PTGS2 +(-0.130) p=0.789, +0.044 p=0.896')
print('GSE67306 wild-type mouse hippocampus (4 vs 5, 375 ppm ibuprofen chow): Ptgs2 probe 10350516 log2FC +0.210 p=0.111')
# GSE120596
print('\nGSE120596 postoperative PBMC change vs within-subject baseline at post-surgery_1')
print('PTGS2 partial responder n=8 mean log2FC 1.192 p=0.0487; complete n=7 0.577 p=0.246; placebo n=7 0.875 p=0.0184')
print('PTGS1 partial n=8 0.229 p=0.0775; complete n=7 0.018 p=0.904; placebo n=7 0.168 p=0.223')
