import pandas as pd
br=pd.read_csv('inputs/breast_screened.csv')
br['ER_pos']=br['ESR1']>=8
for col in ['prmt5_chronos','prmt5_ceres','prmt5_dep24']:
    t=br.dropna(subset=[col]).groupby(['ER_pos','rb1_loss_strict'])[col].agg(['count','mean','median','std']).round(3)
    print('==',col); print(t); print()
# RB1-loss line listing
print(br.loc[br.rb1_loss_strict,['sampleId','DepMapID','ESR1','ER_pos','rb1_trunc','rb1_deepdel','prmt5_chronos','prmt5_ceres','prmt5_dep24']].to_string(index=False))
br.to_csv('outputs/breast_final_table.csv',index=False)
