import sys,gzip,re,os
sys.path.insert(0,'/app/analysis/scripts')
import dnsfix,requests
url=sys.argv[1]; out=sys.argv[2]; pat=re.compile(sys.argv[3],re.I)
r=requests.get(url,stream=True,timeout=600)
print(r.status_code,r.headers.get('content-length'),r.headers.get('content-type'),flush=True)
r.raise_for_status()
with gzip.GzipFile(fileobj=r.raw) as gz, open(out,'w') as fo:
    in_table=False; n=0; hits=0
    for raw in gz:
        line=raw.decode('utf-8','replace')
        n+=1
        if line.startswith('!platform_table_begin'):
            in_table=True; fo.write(line); continue
        if line.startswith('!platform_table_end'):
            fo.write(line); break
        if in_table:
            if line.startswith('ID\t') or pat.search(line):
                fo.write(line); hits += bool(pat.search(line))
        if n%1000000==0: print('lines',n,'hits',hits,flush=True)
print('done lines',n,'hits',hits)
