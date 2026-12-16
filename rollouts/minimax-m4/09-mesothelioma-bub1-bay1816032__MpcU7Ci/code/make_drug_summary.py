import pandas as pd
x=pd.read_csv('/app/analysis/sgc_bay_measurements.csv',sep='\t')
print(x.to_string(index=False))
