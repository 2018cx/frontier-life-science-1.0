#!/usr/bin/env python3
import xml.etree.ElementTree as ET
import pandas as pd
ROOT='/app/analysis'
rows=[]
for p in ['4OGY','4OGX','4PUB','7QOX','7QOT']:
 e=ET.parse(f'{ROOT}/rcsb/{p}_validation.xml').getroot().find('Entry').attrib
 rows.append({k:e.get(k) for k in ['pdbid','PDB-resolution','PDB-R','PDB-Rfree','clashscore','percent-rama-outliers','percent-rota-outliers','DataCompleteness','percent-RSRZ-outliers']})
d=pd.DataFrame(rows);d.to_csv(f'{ROOT}/tables/structure_validation.tsv',sep='\t',index=False);print(d.to_string(index=False))
