import requests, time, json
URL="https://gnomad.broadinstitute.org/api/"
def gql(q, tries=8):
    last=None
    for i in range(tries):
        try:
            r=requests.post(URL, json={'query':q}, timeout=60)
            if r.status_code==200:
                d=r.json()
                if 'errors' not in d: return d['data']
                last=json.dumps(d['errors'])[:300]
            else: last=f"HTTP {r.status_code} {r.text[:200]}"
        except Exception as e: last=repr(e)[:160]
        time.sleep(1.2*(i+1))
    raise RuntimeError(last)
