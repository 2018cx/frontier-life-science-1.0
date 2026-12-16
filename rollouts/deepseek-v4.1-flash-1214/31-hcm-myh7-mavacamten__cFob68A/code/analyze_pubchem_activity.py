import json
x=json.load(open('/app/data/raw/pubchem_mavacamten_assays.json'))
rows=[]
for obj in x['Table']['Row']:
    v=next(iter(obj.values()))
    rows.append(dict(zip(['AID','Panel Member ID','SID','CID','Activity Outcome','Target Accession','Target GeneID','Activity Value [uM]','Activity Name','Assay Name','Assay Type','PubMed ID','RNAi'],v)))
print('Total PubChem assay-summary rows for mavacamten CID 117761397:',len(rows))
for v in rows:
    if v['AID'] in ('2116512','2129038','1774096','1774155'):
        print(json.dumps({k:v[k] for k in ['AID','SID','CID','Activity Outcome','Activity Value [uM]','Activity Name','Assay Name','Assay Type','PubMed ID']}))
