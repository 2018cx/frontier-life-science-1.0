import pandas as pd,json
x=json.load(open('analysis/raw/pubchem_assays.dat'))['Table'];cols=x['Columns']['Column']
want={1835417:'biochemical low ATP',1835418:'biochemical high ATP',1835419:'SPR binding',1835420:'ePCA competition',1835421:'TR-FRET',1835422:'cellular H2A-T120 phosphorylation',1835424:'DiscoverX competition',2041397:'TR-FRET 10 uM ATP',2056824:'SPR catalytic domain'}
out=[]
for rr in x['Row']:
 r=dict(zip(cols,rr['Cell']))
 aid=int(r['AID'])
 if aid in want and r['CID']=='118958833' and r['Activity Value [uM]']:
  out.append({'AID':aid,'assay':want[aid], 'metric':r['Activity Name'],'value_uM':float(r['Activity Value [uM]']),'outcome':r['Activity Outcome'],'target':r['Target Accession']})
df=pd.DataFrame(out).drop_duplicates(['AID','metric','value_uM']);df.to_csv('analysis/tables/drug_summary.csv',index=False)
print(df.to_string(index=False))
low=df.loc[df.AID.eq(1835417),'value_uM'].iloc[0];high=df.loc[df.AID.eq(1835418),'value_uM'].iloc[0]
print(f'high/low ATP IC50 ratio: {high/low:.6f}')
