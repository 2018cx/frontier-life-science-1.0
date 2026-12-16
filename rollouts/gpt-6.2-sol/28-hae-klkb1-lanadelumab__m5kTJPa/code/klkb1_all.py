from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json,xml.etree.ElementTree as X,re,time
import requests
P=Path('analysis/raw'); ids=json.loads((P/'cv_KLKB1_all.json').read_text())['esearchresult']['idlist']
def download(i):
 out=P/f'klkb1_all_{i}.xml'
 if out.exists(): return
 sub=ids[i:i+30]; params=dict(db='clinvar',retmode='xml',rettype='vcv',id=','.join(f'VCV{int(j):09d}' for j in sub))
 for attempt in range(2):
  try:
   r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',params=params,timeout=8); r.raise_for_status(); ar=X.fromstring(r.content).findall('VariationArchive');
   if len(ar)!=len(sub): raise ValueError(f'expected {len(sub)} got {len(ar)}')
   out.write_bytes(r.content); return
  except Exception as e:print(i,repr(e),flush=True);time.sleep(1)
with ThreadPoolExecutor(2) as e:list(e.map(download,range(0,len(ids),30)))
seen=set(); ae=set(); candidates=set(); pk=set(); kd=set(); condition_names=set(); hae_ids={'C0019243','C1857728','C5543503','C0002994'}
for f in P.glob('klkb1_all_*.xml'):
 for v in X.parse(f).findall('VariationArchive'):
  i=v.get('VariationID');
  if i not in ids or v.findtext('RecordStatus')!='current':continue
  seen.add(i); alleles=v.findall('ClassifiedRecord/SimpleAllele/GeneList/Gene')+v.findall('ClassifiedRecord/Haplotype/SimpleAllele/GeneList/Gene')
  if not any(a.get('Symbol')=='KLKB1' for a in alleles):continue
  kd.add(i)
  for a in v.findall('ClassifiedRecord/RCVList/RCVAccession/ClassifiedConditionList/ClassifiedCondition'):
   s=a.text or ''; condition_names.add(s);
   if a.get('ID') in hae_ids or re.search('angio[ -]?o?edema|angioneurotic|\\bHAE\\b|Quincke',s,re.I):ae.add((i,s))
   if re.search('prekallikrein deficiency',s,re.I):pk.add(i)
  for t in v.findall('.//ObservedIn/TraitSet/Trait/XRef'):
   if (t.get('DB'),t.get('ID'))==('HP','HP:0100665'):candidates.add(i)
print('KLKB1 query recovered current / indexed',len(seen),len(ids),'missing',len(set(ids)-seen),'allele gene verified',len(kd),'distinct RCV condition labels',len(condition_names),'PKK deficiency',len(pk),'AE matches',sorted(ae),'AE HPO observed',sorted(candidates))
