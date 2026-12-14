import sys, subprocess
URL="https://storage.googleapis.com/pubchem/BigQuery/cid_inchi_inchikey_smiles.txt"
SIZE=30993143231
target=int(sys.argv[1])
def fetch(pos, span=8192):
    end=min(pos+span, SIZE-1)
    for attempt in range(8):
        try:
            r=subprocess.run(['curl','-s','--retry','4','--retry-all-errors','--max-time','90',
                              '-r',f'{pos}-{end}',URL],capture_output=True,timeout=120)
            txt=r.content.decode('utf-8','ignore')
            nl=txt.find('\n')
            line=txt[nl+1:txt.find('\n',nl+1)]
            if line and '|' in line:
                return int(line.split('|',1)[0]), line
        except Exception as e:
            pass
    raise RuntimeError(f'fetch failed at {pos}')
lo, hi = 0, SIZE-1
for _ in range(70):
    mid=(lo+hi)//2
    cid, line = fetch(mid)
    if cid==target:
        print(line); break
    if cid<target: lo=mid+1
    else: hi=mid-1
else:
    print('NOT FOUND', lo, hi)
