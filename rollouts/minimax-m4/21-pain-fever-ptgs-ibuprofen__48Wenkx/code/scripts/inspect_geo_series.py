import gzip,sys,re,os
for acc in sys.argv[1:]:
 p=f'/app/analysis/raw/geo/{acc}_matrix_{acc}_series_matrix.txt.gz'
 print('\n'+'='*20,acc,'='*20)
 fields={}
 with gzip.open(p,'rt',errors='replace') as f:
  for line in f:
   if line.startswith('!Series_title'): print(line.strip()[:500])
   if line.startswith('!Series_overall_design'): print(line.strip()[:2000])
   if line.startswith('!Series_summary'): print(line.strip()[:1500])
   if line.startswith('!Series_supplementary_file'): print(line.strip())
   if line.startswith('!Sample_title'): fields['title']=line.rstrip('\n').split('\t')[1:]
   if line.startswith('!Sample_geo_accession'): fields['gsm']=line.rstrip('\n').split('\t')[1:]
   if line.startswith('!Sample_characteristics_ch1'):
    vals=[x.strip('"') for x in line.rstrip('\n').split('\t')[1:]]
    key=vals[0].split(':')[0] if vals and ':' in vals[0] else f'char{len(fields)}'
    fields[key]=vals
   if line.startswith('!Sample_data_processing'):
    vals=[x.strip('"') for x in line.rstrip('\n').split('\t')[1:]]
    fields.setdefault('processing',[]).append(vals[0] if vals else '')
   if line.startswith('!Sample_description'):
    vals=[x.strip('"') for x in line.rstrip('\n').split('\t')[1:]]
    fields.setdefault('description',[]).append(vals)
 for k,v in fields.items():
  if k in ('gsm',): continue
  if isinstance(v,list) and v and isinstance(v[0],list):
   print('FIELD',k)
   for row in v[:5]: print('  ',sorted(set(row))[:20])
  else: print('FIELD',k, sorted(set(v))[:60])
 print('N',len(fields.get('gsm',[])))
