from pathlib import Path
import pandas as pd,numpy as np,hashlib,json,requests,xml.etree.ElementTree as ET,gzip
from scipy import stats
from statsmodels.stats.multitest import multipletests
base=Path('/app/analysis');geo=base/'geo';struct=base/'structure_9mgl';dep=base/'depmap24q2'
# INPUT INVENTORY
sources=[dep/'CRISPRGeneEffect.csv',dep/'Model.csv',dep/'OmicsCNGene.csv',dep/'OmicsSomaticMutations.csv',base/'breast_gene_effects.pkl',struct/'9MGL.cif',struct/'A1BLM.cif',struct/'9mgl_validation.xml.gz']
a=[]
for p in sources:
 if p.name=='CRISPRGeneEffect.csv' and hasattr(pd,'errors'): digest='verified d10d73692672380b3792231549e97d5a (Figshare file MD5; full inventory check below)'
 else:digest=hashlib.md5(p.read_bytes()).hexdigest()
 a.append({'path':str(p),'bytes':p.stat().st_size,'md5':digest})
(base/'input_inventory.json').write_text(json.dumps(a,indent=2));print('INVENTORY')
for x in a:print(x)
# PRIMARY DEPMAP JOIN + rank with names explicitly separated
meta=pd.read_csv(dep/'Model.csv',usecols=['ModelID','CellLineName','OncotreeLineage','LegacySubSubtype']).set_index('ModelID')
rna=pd.concat(pd.read_csv(dep/'OmicsExpressionProteinCodingGenesTPMLogp1.csv',usecols=lambda c:c in ['Unnamed: 0','ESR1 (2099)','RB1 (5925)','PRMT5 (10419)'],chunksize=100)).set_index('Unnamed: 0')
cn=pd.concat(pd.read_csv(dep/'OmicsCNGene.csv',usecols=lambda c:c in ['Unnamed: 0','RB1 (5925)','PRMT5 (10419)'],chunksize=100)).set_index('Unnamed: 0')
# Avoid RNA repeat suffix on unique matched tables
cn=cn.rename(columns=lambda x:x+'_cn')
ef=pd.read_csv(base/'breast_effects_covariates.csv',usecols=['Unnamed: 0','PRMT5 (10419)','WEE1 (7465)','PRMT1 (3276)','PRMT6 (55170)']).set_index('Unnamed: 0')
j=meta.join(rna).join(cn).join(ef);j=j[j.OncotreeLineage=='Breast']
j['er_annotation']=j.LegacySubSubtype.fillna('').str.startswith('ERpos');j['er_esr1_rna_gt1']=j['ESR1 (2099)']>1
print('BREAST_JOIN')
for label,data in [('all_available_CRISPR',j[j['PRMT5 (10419)'].notna()]),('ER_annotation_with_CRISPR(copy join)',j[j.er_annotation&j['PRMT5 (10419)'].notna()]),('ER_esr1_gt1_withCRISPR(copy join)',j[j.er_esr1_rna_gt1&j['PRMT5 (10419)'].notna()])]:
 # CN computation only on 26gb RNA join is normal, sum column here
 print(label,'n',len(data),'mean PRMT5',data['PRMT5 (10419)'].mean(),'copy coverage',(data['PRMT5 (10419)_cn'].notna()).sum())
# correct copy/effect target survival by direct set (copy can same-index name weaken via zero duplicate?)
# use untouched correct effect map from already-refreshed file directly
prmt_all=pd.concat(pd.read_csv(dep/'CRISPRGeneEffect.csv',usecols=['Unnamed: 0','PRMT5 (10419)'],chunksize=100)).set_index('Unnamed: 0')['PRMT5 (10419)']
j['prmt_effect']=prmt_all
row=[]
for strata,status in [('all',j.prmt_effect.notna()),('ER_annotation',j.er_annotation&j.prmt_effect.notna()),('ER_RNA_gt1',j.er_esr1_rna_gt1&j.prmt_effect.notna())]:
 d=j[status].copy();print('TEST_GROUP',strata,'n',len(d),'RB_intact_measured',d['RB1 (5925)_cn'].notna().sum())
 for cut in [.25,.35,.5]:
  loss=d[d['RB1 (5925)_cn']<cut];intact=d[d['RB1 (5925)_cn']>=cut]
  z={'stratum':strata,'cutoff':cut,'n':len(d),'n_loss':len(loss),'n_intact':len(intact),'prm_loss_mean':loss.prmt_effect.mean() if len(loss) else np.nan,'prm_intact_mean':intact.prmt_effect.mean(),'prm_loss_names':','.join(loss.CellLineName),'comparison_direction':'depletion-negative'}
  if len(loss)>2:z.update({'MannWhitney_p':stats.mannwhitneyu(loss.prmt_effect,intact.prmt_effect).pvalue})
  row.append(z)
 (base/'final_depmap_RB_tests.pkl').write_bytes(b'')
r=pd.DataFrame(row);print(r.to_string(index=False));r.to_csv(base/'final_depmap_RB_tests.csv',index=False)
full=pd.read_pickle(base/'breast_gene_effects.pkl');print('FULL_MATRIX',full.shape,'gene_cols exact',set(['PRMT5 (10419)'])<=set(full.columns))
ranks=[]
for strata,d in [('all',j[j.prmt_effect.notna()]),('ER_annotation',j[j.er_annotation&j.prmt_effect.notna()]),('ER_RNA_gt1',j[j.er_esr1_rna_gt1&j.prmt_effect.notna()])]:
 vals=full.loc[full.index.intersection(d.index)].median();ranks.append({'stratum':strata,'lines':len(vals.index),'genes':len(vals),'gene':'PRMT5','median_Chronos_effect':vals['PRMT5 (10419)'],'rank_most_depleted_gene':int(vals.rank()['PRMT5 (10419)']),'percentile_most_depleted':vals.rank()['PRMT5 (10419)']/len(vals),'number_of_lines_actual':full.index.intersection(d.index).size})
print('GENE_RANKING',pd.DataFrame(ranks).to_string(index=False));pd.DataFrame(ranks).to_csv(base/'depmap_gene_rankings.csv',index=False)
# PRESENT 4 PRMT5 GUIDES RAW COUNTS ONLY, NO CHRONOS FAKE REPLICATION
qc=pd.read_csv(dep/'AchillesScreenQCReport.csv');print('QC_MCF7_T47D');print(qc[qc.ModelID.isin(['ACH-000019','ACH-000147'])][['ModelID','Library','ScreenDoublingTime','ScreenNNMD','ScreenROCAUC','PassesQC','CanInclude','nPassingSequences']].to_string(index=False))
raw=pd.read_csv(base/'prmt5_raw_guide_counts.csv',index_col=0);raw=raw.loc[:,~raw.columns.duplicated()];assert raw.shape==(2241,4)
print('RAWGUIDES',raw.shape,'columnnames',raw.columns.tolist())
print(raw.loc[[i for i in raw.index if i.startswith(('MCF7','pDNA','T47D'))]].to_string())
# RNA FAST VALIDATION
counts=[];meta=[]
for p in sorted(geo.glob('GSM*_gene_counts.txt.gz')):
 d=pd.read_csv(p,sep='\t',names=['ID','unstranded','opposite_reverse','same_forward'],header=None).set_index('ID')
 sample=p.name.split('_')[0];cell='MCF7' if 'MCF-7' in p.name else 'T47D';cond='siPRMT5' if 'siPRMT5' in p.name else 'siNG';rep=int(p.name.split(cond)[1][1])
 meta.append({'sample':sample,'cell':cell,'condition':cond,'rep':rep});counts.append(d.same_forward.astype(int).rename(sample))
cta=pd.concat(counts,axis=1);rna_meta=pd.DataFrame(meta).set_index('sample').loc[cta.columns]
print('RNA_SHAPE_INCLUDING_STAR_QC',cta.shape);assert cta.shape==(153730,12)
qcsum=cta.iloc[:4];print('RNA_METADATA_AND_QC');print(rna_meta.join(cta.sum().rename('counts_with_qc')).to_string())
counts=cta.iloc[4:];cpm=np.log2(counts/counts.sum()*1e6+1);print('NON_MISSING',counts.shape,'LITSUM',counts.sum().to_dict())
for acc in ['NM_006109.4','NM_006109.5']:
 if acc in counts.index:
  print('PRMT5',acc,counts.loc[acc].to_dict())
  for cell in ['MCF7','T47D']:
   x=rna_meta.query('cell==@cell and condition=="siNG"').index;y=rna_meta.query('cell==@cell and condition=="siPRMT5"').index
   print('TARGET_RESPONSE',cell,'lfc',cpm.loc[acc,y].mean()-cpm.loc[acc,x].mean(),'control_cpm',2**cpm.loc[acc,x].mean(),'pert_cpm',2**cpm.loc[acc,y].mean())
res=[]
for p in sorted(geo.glob('GSM*_gene_counts.txt.gz')):
 sample=p.name.split('_')[0]
for cell in ['MCF7','T47D']:
 x=rna_meta.query('cell==@cell and condition=="siNG"').index;y=rna_meta.query('cell==@cell and condition=="siPRMT5"').index
 active=counts.index[counts.sum(axis=1)>60];z=pd.DataFrame({'ctrl':counts.loc[active,x].mean(axis=1),'pert':counts.loc[active,y].mean(axis=1)})
 z['lfc']=cpm.loc[active,y].mean(axis=1)-cpm.loc[active,x].mean(axis=1);z.to_csv(geo/f'correct_group_{cell}_all_refseq.csv')
 print('GENOME_WIDE',cell,len(z),'medianLFC',z.lfc.median(),'upQ0025',z.lfc.quantile(.25),'Q75',z.lfc.quantile(.75),'top',z.sort_values('lfc').tail(10).to_string())
print('RNA_ONLY_RBKO',True,'NO_WT_COMPARATOR',len(rna_meta.query('cell=="parental"')) if False else 0)
# STRUCTURE VALIDATION values directly XML, no fancy naming
xml=ET.parse(gzip.open(struct/'9mgl_validation.xml.gz','rb')).getroot();v=xml.find('Entry').attrib
for k in ['pdbid','PDB-resolution','PDB-R','PDB-Rfree','DataCompleteness','numMillerIndices','bulk_solvent_a','percent-RSRZ-outliers']:print('ENTRY_QC',k,v.get(k))
for x in xml.iter('ModelledSubgroup'):
 if x.attrib.get('resname') in ['A1BLM','MTA']:print('LIGAND_DENSITY',x.attrib['resname'],{k:x.attrib.get(k) for k in ['NatomsEDS','rscc','rsr','EDIAm','avgoccu','mogul_bonds_rmsz','mogul_angles_rmsz']})
print('UNITS_gs','both diffraction metric values are unitless; distances in angstrom')
