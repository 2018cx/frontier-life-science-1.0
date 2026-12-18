from pathlib import Path
import math,json,hashlib
import pandas as pd,numpy as np
# Audit inherited text by independently printing key numerical outputs from saved raw inputs only
rawcols=['chrom','pos','ref','alt','rsids','nearest_genes','pval','mlogp','beta','sebeta','af_alt','af_alt_cases','af_alt_controls']
x=pd.read_csv('/app/analysis/tables/finngen_TYK2_region_500kb.tsv',sep='\t',header=0,names=rawcols)
assert x.rsids.dtype=='str'
for rs in ['rs34536443','rs35018800','rs2304256']:
 row=x[x.rsids.eq(rs)];assert len(row)==1
 row=row.iloc[0];print(rs,row.to_dict())
print('significance counts computed region', (x.pval<5e-8).sum(),x.loc[x.pval<5e-8,'nearest_genes'].value_counts().to_dict())
f=json.load(open('/app/data/raw/pubchem/assaysummary.json'));cols=f['Table']['Columns']['Column'];rows=[dict(zip(cols,r['Cell'])) for r in f['Table']['Row']]
for item in ['1579115','1579114','1579116','1579117','2011264','1579030','1579031','1579032','1579033','1579034','1579036']:
 print(item,[{k:r[k] for k in ['Activity Value [uM]','Activity Name','Target Accession']} for r in rows if r.get('AID')==item or r['AID']==item])
# Structure counts correct element scan and methyl topology
els={key:0 for key in ['C','N','O','H','D']}
for l in open('/app/data/raw/rcsb/6NZP.pdb'):
 if l.startswith('HETATM') and l[17:20].strip()=='LB7' and l[17:20].strip()=='LB7' and l[21]=='A':els[l[76:78].strip()]+=1
print('coordinates chain A ligand counts',els);assert els['H']==22 and els['D']==0
# actual raw log-normalized matrix source of responses and human sample geometry
n=pd.read_csv('/app/data/raw/geo/GSE216458_IL23R_normalized_count_matrix.csv.gz',index_col=0);print('n shape',n.shape)
assert(n.dtypes.apply(str).str.startswith('float').all())
for sub in ['HC1','TYK2_P1104A_1','TYK2_P1104A_2']:
 b=n.columns[n.columns.str.startswith(sub+'_Unstimulated')][0];c=n.columns[n.columns.str.startswith(sub+'_IL23')][0]
 print(sub,b,c, float(n.at['SOCS3',c]-n.at['SOCS3',b]))
# no conclusion is imported from source view / summaries; script produced tabular observed differences and comparator assays.
p=Path('/app/proof/report.md');print('report bytes',p.stat().st_size)
