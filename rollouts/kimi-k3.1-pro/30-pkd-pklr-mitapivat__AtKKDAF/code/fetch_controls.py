from pathlib import Path
import json, requests, hashlib, time
root=Path('/app/data/raw')
for d in ['rcsb','clinvar','gtex','geo','ensembl']:(root/d).mkdir(parents=True,exist_ok=True)
q=[
('rcsb','polymer_entity_4IMA_1.json','https://data.rcsb.org/rest/v1/core/polymer_entity/4IMA/1'),
('rcsb','polymer_entity_6NN4_1.json','https://data.rcsb.org/rest/v1/core/polymer_entity/6NN4/1'),
('rcsb','polymer_entity_4IP7_1.json','https://data.rcsb.org/rest/v1/core/polymer_entity/4IP7/1'),
('rcsb','polymer_entity_6NN7_1.json','https://data.rcsb.org/rest/v1/core/polymer_entity/6NN7/1'),
('gtex','annotations.txt','https://storage.googleapis.com/adult-gtex/annotations/v10/metadata-files/GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt'),
('gtex','subject.txt','https://storage.googleapis.com/adult-gtex/annotations/v10/metadata-files/GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt'),
('geo','erythroid_summaries.json','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&id=200313984,200349610,200283513,200283510,200339585,200347231,200249132,200314578,200309999,200309998&retmode=json'),
]
logs=[]
for sec,name,url in q:
 r=requests.get(url,timeout=120); print(sec,name,r.status_code,len(r.content),flush=True)
 if r.status_code==200:
  p=root/sec/name;p.write_bytes(r.content)
  logs.append({'file':str(p),'url':url,'sha256':hashlib.sha256(r.content).hexdigest(),'bytes':len(r.content)})
(root/'fetch_controls_log.json').write_text(json.dumps(logs,indent=2))
