import pandas as pd
for trait in [4080,4079]:
 file=f'analysis/data/CACNA1C_trait_{2 if trait==4080 else 3}.raw.tsv'
 d=pd.read_csv(file,sep='\t');d=d.loc[d.tstat.abs().idxmax():d.tstat.abs().idxmax()]
 print('TRAIT',trait,d.to_string(index=False))
