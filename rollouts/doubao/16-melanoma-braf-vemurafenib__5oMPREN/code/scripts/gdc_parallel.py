import json, os, time, urllib.request, gzip
from concurrent.futures import ThreadPoolExecutor

ids = json.load(open('skcm_maf_ids.json'))['ids']
os.makedirs('skcm_maf', exist_ok=True)

def fetch(fid):
    out = os.path.join('skcm_maf', fid + '.maf.gz')
    if os.path.exists(out):
        try:
            gzip.open(out, 'rb').read(200); return ('skip', fid)
        except Exception:
            os.remove(out)
    last = ''
    for attempt in range(8):
        try:
            req = urllib.request.Request('https://api.gdc.cancer.gov/data/' + fid)
            blob = urllib.request.urlopen(req, timeout=180).read()
            gzip.decompress(blob)
            open(out, 'wb').write(blob)
            return ('ok', fid, len(blob))
        except Exception as e:
            last = type(e).__name__ + ':' + str(e)[:60]
            time.sleep(1.5 + attempt)
    return ('FAIL', fid, last)

fails = []
with ThreadPoolExecutor(max_workers=8) as ex:
    for i, res in enumerate(ex.map(fetch, ids)):
        if res[0] == 'FAIL':
            fails.append(res)
        if (i+1) % 60 == 0:
            print(i+1, 'processed,', len(fails), 'fails', flush=True)
print('DONE. files on disk:', len(os.listdir('skcm_maf')), 'failures:', len(fails))
for f in fails[:10]: print(f)
