import glob,gzip,csv
for f in glob.glob('[0-9]*gz'):
 for l in csv.reader(gzip.open(f,'rt'),delimiter='\t'):
  if not l:continue
  if l[0].startswith(('!Sample_title','!Sample_characteristics','!Sample_platform','!Sample_treatment','!Sample_data_processing')): print(f,';'.join(dict.fromkeys(l[1:]))[:500 if f=='20051.gz' else 150])
  if l[0]=='ID_REF':break
