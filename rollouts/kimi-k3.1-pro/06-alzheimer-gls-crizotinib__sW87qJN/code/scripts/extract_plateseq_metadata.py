import gzip,csv,json
inp='/app/data/GSE97460/GSE97460_family.soft.gz'
rows=[]
for block in gzip.open(inp,'rt').read().split('^SAMPLE = ')[1:]:
 lines=block.splitlines();r={'sample':lines[0].strip()}
 for line in lines:
  if line.startswith('!Sample_title = '):r['title']=line.split(' = ',1)[1]
  if line.startswith('!Sample_source_name_ch1 = '):r['cell']=line.split(' = ',1)[1]
  if line.startswith('!Sample_characteristics_ch1 = '):
   a=line.split(' = ',1)[1]
   r[a.split(': ',1)[0]]=a.split(': ',1)[1] if ': ' in a else a
  if line.startswith('!Sample_extract_protocol_ch1 = RNA-Seq'):r['assay']=line.split(' = ',1)[1]
  if line.startswith('!Sample_description = '): r['file']=line.split(' = ',1)[1]
 rows.append(r)
with open('/app/data/GSE97460/metadata.tsv','w',newline='') as f:
 fields=sorted(set(k for r in rows for k in r));w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)
for r in rows:
 if r.get('drug','').lower() in ['crizotinib','dmso','vehicle'] or 'crizotinib' in r.get('title','').lower():
  print(json.dumps({k:r.get(k) for k in ['sample','title','file','cell','drug','concentration (um)','barcode']}))
print('n_samples',len(rows))
