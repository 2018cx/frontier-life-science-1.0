import pandas as pd,json
f=pd.read_csv('analysis/raw/depmap/OmicsFusionFiltered.csv',low_memory=False)
m=pd.read_csv('analysis/raw/depmap/Model.csv',low_memory=False)
x=f[(f.LeftGene.str.startswith('BCR '))&(f.RightGene.str.startswith('ABL1 '))].copy()
x=x.drop_duplicates('ModelID').merge(m[['ModelID','CellLineName','OncotreePrimaryDisease','OncotreeSubtype']],on='ModelID')
out={'exact_BCR_ABL1_lines':len(x),'disease_counts':x.OncotreePrimaryDisease.value_counts().to_dict(),'median_junction_reads':float(x.JunctionReadCount.median()),'junction_read_range':[int(x.JunctionReadCount.min()),int(x.JunctionReadCount.max())],'median_spanning_fragments':float(x.SpanningFragCount.median()),'spanning_fragment_range':[int(x.SpanningFragCount.min()),int(x.SpanningFragCount.max())],'breakpoints':x.groupby(['LeftBreakpoint','RightBreakpoint']).size().reset_index(name='lines').to_dict('records'),'lines':x[['ModelID','CellLineName','OncotreePrimaryDisease','JunctionReadCount','SpanningFragCount','LeftBreakpoint','RightBreakpoint']].sort_values('CellLineName').to_dict('records')}
print(json.dumps(out,indent=2))
