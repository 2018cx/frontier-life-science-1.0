import json, time, urllib.request, os, tarfile, gzip, io

ids = json.load(open('skcm_maf_ids.json'))['ids']
os.makedirs('skcm_maf', exist_ok=True)
batches = [ids[i:i+40] for i in range(0, len(ids), 40)]
done = set(os.listdir('skcm_maf'))
for bi, batch in enumerate(batches):
    payload = json.dumps({'ids': batch}).encode()
    for attempt in range(5):
        try:
            req = urllib.request.Request('https://api.gdc.cancer.gov/data', data=payload,
                                         headers={'Content-Type':'application/json'})
            blob = urllib.request.urlopen(req, timeout=300).read()
            tf = tarfile.open(fileobj=io.BytesIO(blob), mode='r:gz')
            tf.extractall('skcm_maf')
            print('batch', bi, 'ok', len(blob)//1024, 'KB', flush=True)
            break
        except Exception as e:
            print('batch', bi, 'attempt', attempt, 'fail:', type(e).__name__, str(e)[:80], flush=True)
            time.sleep(3)
    else:
        raise SystemExit('batch %d failed permanently' % bi)
n = sum(len(files) for _,_,files in os.walk('skcm_maf'))
print('TOTAL FILES:', n)
