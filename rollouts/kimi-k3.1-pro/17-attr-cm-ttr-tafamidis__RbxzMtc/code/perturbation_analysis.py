import pandas as pd,numpy as np,glob,re,json
from scipy.stats import mannwhitneyu
from pathlib import Path
out=[]
for path in glob.glob('/app/data/pride/PXD071928_processing/**/*.xlsx',recursive=True):
 name=Path(path).name
 if not name.startswith('20210602'):continue
 variant=re.search(r'TTR(wt|v30m|v122i)',name,re.I).group(1).lower()
 ligand='nodrug' if 'nodrug' in name else ('tolca' if 'tolca' in name else 'm23')
 replicate=int(re.search(r'_(\d+)\.raw',name).group(1))
 spectra=pd.concat([pd.read_excel(path,sheet_name=sn,header=0) for sn in pd.ExcelFile(path).sheet_names if sn=='Spectra'])
 # Spectral rows: an inferred oxidised fraction will overcount under ionisation/Library-Search bias.
 modified=spectra['Modification Type(s)'].notna().sum();total=len(spectra)
 out.append({'variant':variant,'ligand':ligand,'replicate':replicate,'rows':total,'modified_modification_type_rows':modified,'modified_fraction':modified/total,'byetop_score':None,'forward_intensity':float(pd.read_excel(path,sheet_name='Proteins',header=0).iloc[0,5])})
pd.DataFrame(out).to_csv('/app/analysis/fpop_spectral_counts.csv',index=False)
x=pd.DataFrame(out)
print(x.sort_values(['variant','ligand','replicate']).to_string(index=False))
print('\nCONDITION MEANS OF MODIFICATION-TYPE SPECTRAL ROWS: quantitatively descriptive only; spectra are not unique residues and no peptide multiplicity correction')
print(x.groupby(['variant','ligand']).mean(numeric_only=True).to_string())
print('\nFACTUAL DEPOSIT-METADATA AUDIT')
for f in ['wt-ppr_final_TTR.xlsx','v122i-ppr_TTR.xlsx','v30m-ppr_TTR.xlsx']:
 d=pd.read_excel('/app/data/pride/'+f,header=1)
 print(f,'states',d.iloc[:,0].unique(),'columns',list(d.loc[0]) if False else list(d.columns[:18]))
 print('total peptides',len(d),'peptide sequences',d.Sequence.nunique())
 print(d.iloc[:,0].value_counts())
