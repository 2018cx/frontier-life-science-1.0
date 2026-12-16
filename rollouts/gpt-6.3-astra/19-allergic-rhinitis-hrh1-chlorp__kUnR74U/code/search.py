from find import *
d={f'dc{i}':'https://api.datacite.org/dois?query='+q+'&resource-type-id=dataset&page%5Bsize%5D=60' for i,q in enumerate(['chlorpheniramine','chlorphenamine','HRH1','mepyramine'])}
d['h1assay']='https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/target/genesymbol/HRH1/aids/JSON?aid_type=all'
for k,v in batch(d).items():
 if not v:continue
 if k.startswith('dc'):
  for i in json.loads(v)['data']:
   t=i['attributes']['titles'][0]['title'];
   if re.search('histamine|pharmacokinet|HRH1|receptor|binding|plasma',t,re.I):print(k,i['attributes']['publisher'],t[:115])
 else:print(v[:150])
