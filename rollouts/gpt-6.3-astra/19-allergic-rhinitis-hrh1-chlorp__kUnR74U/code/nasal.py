from find import *
d={}
for u in re.findall('ftp://[^ ]+?filtered_(?:matrix.mtx|features.tsv).gz',open('261706soft').read()):
 f=u.split('/')[-1];d[f]=u.replace('ftp:','https:');d['alt'+f]='https://www.ncbi.nlm.nih.gov/geo/download/?acc='+f.split('_')[0]+'&format=file&file='+f
for k,v in batch(d).items():print(k,len(v))
