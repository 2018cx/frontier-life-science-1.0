from geo import base,ids,fetch,ThreadPoolExecutor,re
items=[]
for i in ids[:3]:
 for f in re.findall('href="(GSE[^" ]+)"',open(i).read()):items.append((f,base(i)+'suppl/'+f))
for i in ['1eqg','4ph9']:
 items.append((i+'.xml.gz',f'https://files.wwpdb.org/pub/pdb/validation_reports/{i[1:3]}/{i}/{i}_validation.xml.gz'))
list(ThreadPoolExecutor(8).map(fetch,items))
