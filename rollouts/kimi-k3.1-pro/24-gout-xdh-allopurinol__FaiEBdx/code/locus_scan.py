import zipfile,csv,io,json,statistics,math
start,end=31557187,31637581
results={}
p='/app/data/raw/GUGC_MetaAnalysis_Results_UA.csv.zip'
z=zipfile.ZipFile(p)
with z.open(z.namelist()[0]) as f:
 t=io.TextIOWrapper(f)
 reader=csv.reader(t,delimiter='\t')
 header=next(reader)
 print('URATE HEADER',header)
 if len(header)<4:reader=csv.reader(t,delimiter=',');header=next(reader);print('adjusted header',header)
 rows=[]
 for i,values in enumerate(reader):
  if i<2:print('ROW',values)
  chrom,pos=values[0],values[1]
  if chrom=='2' and start-500000<=int(pos)<=end+500000: rows.append(values)
with open('/app/analysis/tables/urate_GCST001791_XDH.tsv','w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(header);w.writerows(rows)
print('N rows',len(rows),'header',header)
