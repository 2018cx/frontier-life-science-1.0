from pathlib import Path
import pandas as pd,numpy as np,json
from scipy import stats
from Bio.PDB import MMCIF2Dict
r=Path('/app/analysis/raw');o=Path('/app/analysis/results');meta={}
# Sanger-only phenotype source from combined archive
p=r/'Sanger_fitness/Project_score_combined_Sanger_v2_Broad_21Q2_fitness_scores_fold_change_values_20250624.tsv'
x=pd.read_csv(p,sep='\t',low_memory=False)
x=x.rename(columns={'Unnamed: 1':'symbol','Unnamed: 2':'ensembl_gene_id'});meta=x.set_index('model_name').iloc[:3]
egfr=x[x.symbol.eq('EGFR')].iloc[0]
genes=['EGFR','KRAS','A1BG','A1CF','A2M','RPL3']
rows=[]
for c in x.columns[3:]:
 if c in ['Unnamed: 1','Unnamed: 2']:continue
 d={'screen_name':c,'model_id':meta.loc['model_id',c],'source':meta.loc['source',c],'qc':meta.loc['qc_pass',c]}
 for gene in genes:
  z=x[x.symbol.eq(gene)]
  if len(z):d[gene]=pd.to_numeric(z[c],errors='coerce').iloc[0]
 rows.append(d)
s=pd.DataFrame(rows)
models=pd.read_csv(r/'CMP_model_list_20261013.csv')
mut=pd.read_csv(r/'CMP_mutations_summary_20260724.csv.gz');eg=mut[mut.gene_symbol.eq('EGFR')]
can=eg[(eg.effect.eq('inframe')&eg.protein_mutation.fillna('').str.match(r'p.[A-Z](74[4-9]|75[0-9]|76[0-1])_'))|eg.protein_mutation.eq('p.L858R')]
s=s.merge(models[['model_id','tissue','cancer_type','cancer_type_detail','BROAD_ID','model_name','parent_id']],on='model_id',how='left')
s=s[s.source.eq('Sanger') & s.qc.eq('TRUE') & s.tissue.eq('Lung') & s.parent_id.isna()]
s['exon19']=s.model_id.isin(can[can.protein_mutation.isna()|~can.protein_mutation.eq('p.L858R')].model_id)
s['L858R']=s.model_id.isin(can[can.protein_mutation.eq('p.L858R')].model_id);s['activating']=s.exon19|s.L858R
s['other_EGFR']=~s.activating & s.model_id.isin(eg.model_id)
s.to_csv(o/'Sanger_only_lung_fitness_controls.tsv',sep='\t',index=False)
print('Sanger raw fitness directions negative depletion; only source Sanger and qc TRUE')
print(s[s.activating][['screen_name','model_id','model_name','EGFR','KRAS','A1BG','A1CF','A2M','BROAD_ID','cancer_type_detail']].to_string(index=False))
d=s[s.cancer_type_detail.eq('Lung Adenocarcinoma')]
a=d[d.activating].EGFR;b=d[~d.other_EGFR].EGFR
print('Sanger LUAD n=',len(a),'controls',len(b),'mean EGFR FC',a.mean(),b.mean(),'Mann-Whitney less P',stats.mannwhitneyu(a,b,alternative='less').pvalue)
# scale BF source name handled if available
p=r/'Sanger_fitness/Project_score_combined_Sanger_v2_Broad_21Q2_fitness_scores_scaled_bayesian_factors_fold_change_values_20250624.tsv'
try:
 z=pd.read_csv(r/'Sanger_fitness/Project_score_combined_Sanger_v2_Broad_21Q2_fitness_scores_scaled_bayesian_factors_fold_change_values_20250624.tsv',sep='\t')
except:pass
# EGFR CN only, not use partially downloaded prior file
cn=r/'OmicsAbsoluteCNGene.csv'
if cn.exists():
 z=pd.read_csv(cn,nrows=0,index_col=0);egcol=[c for c in z.columns if c.startswith('EGFR')];print('CN file size',cn.stat().st_size,'EGFR cols',egcol)
 if len(egcol)>0 and egcol[0]:
  cnread=pd.read_csv(cn,index_col=0,usecols=['Unnamed: 0',egcol[0]]);print('CN dimension',len(cnread))
# Geometry 6LUD - is non-covalent alternative in C797S frame. Explicit nearest/min posing.
m=MMCIF2Dict.MMCIF2Dict(r/'6LUD.cif')
from Bio.PDB import MMCIFParser
s=MMCIFParser(QUIET=True).get_structure('6LUD',r/'6LUD.cif')[0]['A']
lig=[z for z in s if z.resname=='YY3'][0]
ser=next((z for z in s if z.id[0]==' ' and z.id[1]==797),None)
protein=[a for aa in s if aa.id[0]==' ' for a in aa if a.element!='H']
for a in lig:
 d=sorted([(float(np.linalg.norm(a.coord-b.coord)),b.name,b.get_parent().resname,b.get_parent().id[1]) for b in protein])
 print(a.name)
print('6LUD ligand atoms',len(lig),'min protein contacts')
for aa in lig:
 nearest=min([(float(np.linalg.norm(aa.coord-b.coord)),b.name,b.get_parent().resname,b.get_parent().id[1]) for b in protein])
 print(aa.name,nearest)
# GLU865ALA etc not mutations necessary to argue misfold
# Dose validation exclude non-LUAD due to resolved older label check details.
n=pd.read_csv(o/'GDSC_NSCLC_validated.tsv',sep='\t');cmp=pd.read_csv(r/'CMP_model_list_20261013.csv')
n=n.merge(cmp[['model_id','cancer_type_detail']],left_on='SANGER_MODEL_ID',right_on='model_id',how='left',suffixes=('','_CMP'))
g=n[n.activating]
print('GDSC dose carrier classification current CMP metadata')
print(g[['CELL_LINE_NAME','cancer_type_detail','cancer_type_detail_CMP','LN_IC50']].to_string(index=False))
a=n[n.cancer_type_detail_CMP.eq('Lung Adenocarcinoma')&n.activating].LN_IC50;b=n[n.cancer_type_detail_CMP.eq('Lung Adenocarcinoma')&~n.activating].LN_IC50
print('strict LUAD n carriers',len(a),'control',len(b),'delta',a.mean()-b.mean(),'MWlessP',stats.mannwhitneyu(a,b,alternative='less').pvalue if len(a) else None)
print('LUAD carrier table',n[n.cancer_type_detail_CMP.eq('Lung Adenocarcinoma')&n.activating][['CELL_LINE_NAME','LN_IC50','AUC']].to_string(index=False))
(o/'validated_strict_subtype.json').write_text(json.dumps({'LUAD_n':len(a),'n_controls':len(b),'delta_lnIC50':a.mean()-b.mean(),'MW_p':stats.mannwhitneyu(a,b,alternative='less').pvalue},indent=2))
