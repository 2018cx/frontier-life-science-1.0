#!/usr/bin/env python3
"""Audit key numerical claims in proof/report.md against analysis outputs."""
import pandas as pd, numpy as np, json, re
checks=[]
def check(name,condition,value):
 checks.append((name,bool(condition),value))
# ADRB2 assay
s=pd.read_csv('analysis/results/pubchem_aid1963593_salbutamol_provider_fits.csv')
check('provider median potency',abs(s.potency_uM.median()-0.06405)<1e-9,s.potency_uM.median())
o=pd.read_csv('analysis/results/pubchem_aid1963593_constrained_fits.csv');q=o[o.name=='salbutamol']
check('constrained median EC50',abs(q.ec50_uM.median()-0.06888498934701925)<1e-12,q.ec50_uM.median())
a=pd.read_csv('analysis/results/pubchem_aid1963592_salbutamol_antagonist_mode.csv')
check('antagonist mode 4 activator 2 inconclusive',a.phenotype.value_counts().to_dict()=={'Activator':4,'Inconclusive':2},a.phenotype.value_counts().to_dict())
# Structures
c=pd.read_csv('analysis/results/salbutamol_structure_contacts.csv')
check('7DHI 12 contacts',len(c[(c.pdb=='7DHI')&(c.receptor_chain=='R')])==12,len(c[(c.pdb=='7DHI')&(c.receptor_chain=='R')]))
pose=pd.read_csv('analysis/results/salbutamol_pose_comparison.csv')
check('6H7M pose RMSD',np.allclose(pose[pose.structure=='6H7M'].ligand_heavy_atom_RMSD_A,[0.415155,0.399092],atol=1e-6),pose[pose.structure=='6H7M'].ligand_heavy_atom_RMSD_A.tolist())
g=pd.read_csv('analysis/results/7DHI_ADRB2_Gs_alpha_contacts.csv')
check('7DHI 69 Gs contacts',len(g)==69,len(g))
# Single cell
x=pd.read_csv('analysis/results/krasnow_lung_10x_celltype_summary.csv');r=x[x.cell_type=='Airway Smooth Muscle'].iloc[0]
check('10x ASM ADRB2 4/693',r.ADRB2_positive_cells==4 and r.n_cells==693,(r.ADRB2_positive_cells,r.n_cells))
check('10x ASM ADRB2 pooled CPM',abs(r.ADRB2_pooled_CPM-1.267978)<1e-6,r.ADRB2_pooled_CPM)
x=pd.read_csv('analysis/results/krasnow_lung_smartseq2_celltype_summary.csv');r=x[x.cell_type=='Airway Smooth Muscle'].iloc[0]
check('SmartSeq ASM ADRB2 1/346',r.ADRB2_positive_cells==1 and r.n_cells==346,(r.ADRB2_positive_cells,r.n_cells))
# GSE58434 paired
r=pd.read_csv('analysis/results/GSE58434_ADRB2_paired_values.csv');a=r[r.treatment=='Albuterol'];v=r[r.treatment=='Vitamin-D']
check('GSE58434 albuterol 16/18 decrease',(a.log2FC<0).sum()==16,(a.log2FC<0).sum())
check('GSE58434 albuterol mean',abs(a.log2FC.mean()+0.2829824052585787)<1e-12,a.log2FC.mean())
check('GSE58434 vitamin D mean',abs(v.log2FC.mean()-0.0011481331967195068)<1e-12,v.log2FC.mean())
# GWAS
w=pd.read_csv('analysis/results/GCST010043_asthma_ADRB2_gene_plusminus50kb.tsv',sep='\t');w.P=pd.to_numeric(w.P)
check('GWAS gene window min p',abs(w.P.min()-0.006069)<1e-12,w.P.min())
# Clinical
f=pd.read_csv('analysis/results/clinicaltrials_fev1_outcomes.csv');z=f[(f.nct=='NCT03364608')&(f.outcome=='Change From Baseline in FEV1 AUC0-6')]
vals={r.group:float(r.value) for _,r in z.iterrows()}
check('NCT03364608 Proventil/placebo',vals['Proventil 90 µg']==.240 and vals['Proventil 180 µg']==.282 and vals['Placebo MDI']==.070,vals)
pk=pd.read_csv('analysis/results/salbutamol_clinical_cmax.csv')
check('180 ug Cmax range',np.allclose([pk[pk.dose_ug==180].cmax_nM.min(),pk[pk.dose_ug==180].cmax_nM.max()],[2.5059644,4.09289414]),[pk[pk.dose_ug==180].cmax_nM.min(),pk[pk.dose_ug==180].cmax_nM.max()])
check('800 ug Cmax range',np.allclose([pk[pk.dose_ug==800].cmax_nM.min(),pk[pk.dose_ug==800].cmax_nM.max()],[7.00980662,9.86008]),[pk[pk.dose_ug==800].cmax_nM.min(),pk[pk.dose_ug==800].cmax_nM.max()])
for n,ok,v in checks: print(('PASS' if ok else 'FAIL'),n,v)
print('TOTAL',sum(x[1] for x in checks),'/',len(checks))
if not all(x[1] for x in checks): raise SystemExit(1)
