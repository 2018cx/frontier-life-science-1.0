from pathlib import Path
import json,xml.etree.ElementTree as X,re,csv,collections
P=Path('analysis/raw'); T=Path('analysis/tables')
GENES='SERPING1 F12 PLG KNG1 KLKB1 F11 F10 F2 KLK1'.split()
NAMES={'KLKB1':'P03952','SERPING1':'P05155','F12':'P00748','PLG':'P00747','KNG1':'P01042'}
U={g:json.loads((P/(a+'.json')).read_text()) for g,a in NAMES.items()}
rows=[]
pat={'Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'}
for gene in GENES:
 for q in ('AE','def') if gene in ('SERPING1','F12','PLG','KNG1','KLKB1') else ('AE',):
  ej=json.loads((P/f'cv_{gene}_{q}.json').read_text())['esearchresult']; ids=set(ej['idlist']); rs={r.get('VariationID'):r for f in P.glob(f'vcv_{gene}_{q}_*.xml') for r in X.parse(f).findall('VariationArchive') if r.get('RecordStatus','current')=='current' and r.findtext('RecordStatus')=='current'}
  print('query:',gene,q,'indexed',len(ids),'fetched intersect',len(ids&rs.keys()),'missing',sorted(ids-rs.keys())[:20], 'all indexed',json.loads((P/f'cv_{gene}_all.json').read_text())['esearchresult']['count'])
  for i in ids&rs.keys():
   v=rs[i]; name=v.get('VariationName'); cr=v.find('ClassifiedRecord');
   if cr is None or gene not in {g.get('Symbol') for g in cr.findall('.//GeneList/Gene')}:continue
   for rv in cr.findall('RCVList/RCVAccession'):
    cs=rv.findall('ClassifiedConditionList/ClassifiedCondition'); disease='|'.join(c.text or '' for c in cs); cds='|'.join(c.get('ID','') for c in cs)
    kind='HAE' if any((('angioedema' in (c.text or '').lower()) and ('hereditary' in (c.text or '').lower())) for c in cs) else ('AE' if 'angioedema' in disease.lower() else ('def' if any(k in disease.lower() for k in ['deficiency','hemophilia','fletcher']) else 'other'))
    cl=rv.find('RCVClassifications/GermlineClassification'); desc=cl.findtext('Description','') if cl is not None else ''; rev=cl.findtext('ReviewStatus','') if cl is not None else ''; rows.append((gene,q,i,v.get('Accession'),rv.get('Accession'),name,kind,disease,cds,desc,rev))
with (T/'clinvar_condition_records.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow('gene retrieval variation_id vcv rcv variant phenotype_group disease disease_id classification review'.split());w.writerows(sorted(rows))
for g in GENES:
 print('summary',g)
 for k in ('HAE','AE','def'):
  r={x[2]:x for x in rows if x[0]==g and x[6]==k}; p={x[2]:x for x in sorted(rows) if x[0]==g and x[6]==k and x[9] in pat}; h={x[2]:x for x in sorted(rows) if x[0]==g and x[6]==k and x[9] in pat and 'criteria provided' in x[10] and not x[10].startswith('no ')}
  print(k,'unique records, P/LP, with criteria',len(r),len(p),len(h),'P/LP examples:',[(x[3],x[5],x[7],x[9],x[10]) for x in list(p.values())[:8]])
for g,feat in [('KNG1',[379,380,381,389,390]),('KLKB1',[390,391,434,483,578]),('F12',[328,372,373]),('PLG',[330,580,581]),('SERPING1',[466,467])]:
 s=U[g]['sequence']['value']; print('sequence',g,[(i,s[i-1],s[i-6:i+5]) for i in feat]);
 if g=='KNG1':print('bradykinin 381-389',s[380:389]);
 if g=='F12': print('new site windows','WT',s[322:334],'T328K',s[322:327]+'K'+s[328:334],'T328R',s[322:327]+'R'+s[328:334]);
print('Strict sensitivity: single-condition HAE pathogenic or likely pathogenic records')
for g in GENES:
 ss={x[3]:x[5] for x in rows if x[0]==g and x[6]=='HAE' and '|' not in x[7] and x[9] in pat}; cls=collections.Counter('truncation candidate' if ('Ter)' in v or 'fs)' in v) else 'canonical splice candidate' if re.search(r'\d+[+-][12][ACGT]>',v) else 'other' for v in ss.values()); print(g,len(ss),dict(cls))
print('KLKB1 exact deficiency subset',len({x[3] for x in rows if x[0]=='KLKB1' and 'prekallikrein deficiency' in x[7].lower()}),len({x[3] for x in rows if x[0]=='KLKB1' and 'prekallikrein deficiency' in x[7].lower() and x[9] in pat}))
