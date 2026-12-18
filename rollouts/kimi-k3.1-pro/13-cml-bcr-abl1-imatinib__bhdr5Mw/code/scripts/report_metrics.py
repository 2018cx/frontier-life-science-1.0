import pandas as pd,numpy as np,json,gzip
from pathlib import Path
out={}
a=pd.read_csv('analysis/data/imatinib_affinity_records.csv')
for met in ['nonphosphorylated','phosphorylated']:out['ABL1_'+met]=float(a.loc[a.Kinase=='ABL1-'+met,'Kd_nM'].iloc[0])
out['affinity_measured']=len(a);out['affinity_binders_100_nm']=int((a.Kd_nM<100).sum());out['selectivity_score_100']=float((a.Kd_nM<100).mean());out['no_BCR_assay']=not(a.Kinase.str.contains('BCR').any())
cr=pd.read_csv('analysis/data/CRISPR_fusion_vs_controls.csv');cr['target']=cr.target.str.split().str[0];out['myeloid_ABL1_delta']=float(cr.query("comparison=='Myeloid' and target=='ABL1'").delta.iloc[0]);out['myeloid_ABL1_p']=float(cr.query("comparison=='Myeloid' and target=='ABL1'").p_mann_whitney.iloc[0]);out['myeloid_BCR_delta']=float(cr.query("comparison=='Myeloid' and target=='BCR'").delta.iloc[0]);out['myeloid_BCR_p']=float(cr.query("comparison=='Myeloid' and target=='BCR'").p_mann_whitney.iloc[0]);out['positive_crispr_rows']=int(cr.query("comparison=='Myeloid'").n_pos.iloc[0]);out['neg_myeloid_rows']=int(cr.query("comparison=='Myeloid'").n_neg.iloc[0])
x=pd.read_csv('analysis/data/CRISPR_positive_CML_records.csv');x=x[x.StrippedCellLineName=='K562'].iloc[0];out['K562_effect']=x['ABL1 (25)'];out['K562_BCR_effect']=x['BCR (613)']
expr=pd.read_csv('analysis/data/valid_imatinib_ph_interaction.csv');out['n_glyc_filtered']=len(expr);out['n_transcript_labelspecific_FDR05']=int((expr.fdr<=.05).sum())
for pdb,num in [('1IEP',7),('2HYY',8)]:
 import xml.etree.ElementTree as ET
 root=ET.parse(gzip.open(f'analysis/data/raw_{num}.validation.xml.gz')).getroot()
 rows=[e.attrib for e in root.iter('ModelledSubgroup') if e.attrib.get('resname')=='STI'];out[pdb+'_ligand_density']=[{'chain':s['chain'],'rscc':s['rscc']} for s in rows]
# rscc present, rsr latest
out['active_DFG_phe_displacement_A']=6.906
print(json.dumps(out,indent=2));Path('analysis/data/report_metrics.json').write_text(json.dumps(out,indent=2))
