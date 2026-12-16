import xml.etree.ElementTree as E,gzip,pandas as pd,numpy as np
from pathlib import Path
p=Path('/app/data/raw'); table=pd.read_csv('/app/analysis/tables/structural_contacts.tsv',sep='\t');out=[]
for i,ch in [('6WGL','C'),('3BPN','B'),('3BPO','B')]:
 with gzip.open(p/(i.lower()+'.validation.xml.gz')) as f:d=E.parse(f).getroot()
 s=table.loc[table[i].le(4.5),'UniProt_position'];r={int(x.get('resnum'))+25:x.attrib for x in d.findall('ModelledSubgroup') if x.get('chain')==ch and x.get('altcode')==' ' and 'rscc' in x.attrib};a=[r[j] for j in s if j in r]; print(i,len(a),len(s),'RSCC median/min',np.median([float(x['rscc']) for x in a]), min(float(x['rscc']) for x in a),'RSRZ >2',[int(x['resnum'])+25 for x in a if float(x.get('rsrz','nan'))>2]);
 for j in [64,66,92,94,96,97]:
  if j in r: print(i,j,r[j]['resname'],r[j]['rscc'],r[j].get('rsrz'))
