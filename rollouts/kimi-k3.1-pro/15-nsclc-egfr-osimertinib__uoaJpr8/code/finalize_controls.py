from pathlib import Path
import pandas as pd,numpy as np,json
from scipy import stats
r=Path('/app/analysis/raw');o=Path('/app/analysis/results')
# Cell line raw matched plate measurements, original genotype table and assay normalization.
m=pd.read_csv(r/'CMP_mutations_summary_20260724.csv.gz');
sel=m[(m.gene_symbol=='EGFR') & (m.protein_mutation.isin(['p.L858R','p.T790M']) | m.effect.eq('inframe'))]
print('GDSC raw variant records across selected lines')
print(sel[sel.model_id.isin(['SIDM01067','SIDM00237','SIDM00759','SIDM00745'])][['model_id','model_name','protein_mutation','effect','vaf','data_type']].to_string(index=False))
n=pd.read_csv(o/'GDSC_NSCLC_validated.tsv',sep='\t');cmp=pd.read_csv(r/'CMP_model_list_20261013.csv')
n=n.merge(cmp[['model_id','cancer_type_detail']],left_on='SANGER_MODEL_ID',right_on='model_id',how='left')
g=n[n.activating]
print('Carrier labels test')
print(g[['CELL_LINE_NAME','cancer_type_detail','LN_IC50']].to_string(index=False))
a=n[n.cancer_type_detail.eq('Lung Adenocarcinoma')&n.activating].LN_IC50;b=n[n.cancer_type_detail.eq('Lung Adenocarcinoma')&~n.activating].LN_IC50
res={'n':len(a),'controls':len(b),'delta_lnIC50':a.mean()-b.mean(),'MW_less_p':stats.mannwhitneyu(a,b,alternative='less').pvalue}
print(res)
(o/'strict_luad_test.json').write_text(json.dumps(res,indent=2))
# 95% CI bootstrap for strict LUAD, exploratory exact test and CIs keyed offline seeds
rng=np.random.default_rng(20261216);boot=rng.choice(a,(20000,len(a))).mean(1)-rng.choice(b,(20000,len(b))).mean(1);print('strict LUAD bootstrap',np.quantile(boot,[.025,.975]))
# Audit raw selected curve medians at two endpoints, not new false IC50 value
raw=pd.read_csv(o/'GDSC2_raw_plate_normalized.tsv',sep='\t')
print(raw.groupby(['CELL_LINE_NAME','CONC']).normalized_to_DMSO.agg(['median','mean','std','count']).loc[['HCC-827','PC-14','NCI-H1975','A549']].to_string(index=True))
# Verify 4ZAU non-adduct structure annotation uses wild-type per raw structure ref seq dif
from Bio.PDB import MMCIF2Dict
for pdb in ['4ZAU','6JWL']:
 m=MMCIF2Dict.MMCIF2Dict(r/f'{pdb}.cif')
 print(pdb,'experiments',m.get('_exptl.method'),'seq_records residues',m.get('_struct_ref_seq_dif.db_align_beg'),m.get('_struct_ref_seq_dif.db_align_end'))
 print('title',m.get('_struct.title'),'resolution',m.get('_refine.ls_d_res_high'))
# Non covalent C797S ligand contact at reactive carbon vs Ser797 OG
from Bio.PDB import MMCIFParser
s=MMCIFParser(QUIET=True).get_structure('6LUD',r/'6LUD.cif')[0]['A'];lig=[z for z in s if z.resname=='YY3'];ser=[z for z in s if z.id[0]==' ' and z.id[1]==797][0]
for l in lig:
 for atom in ['C8','C9']:
  a=l[atom]
  distances={at.name:np.linalg.norm(a.coord-at.coord) for at in ser}
  print('6LUD reversible adduct',atom,'distances to SER 797',distances)
# CN small file complete to assess amplification confounding
cmd='remove partial copy misguided not final'
