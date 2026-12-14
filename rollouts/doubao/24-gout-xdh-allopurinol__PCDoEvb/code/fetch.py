import requests, time, sys, os
def get(url, out=None, tries=6, binary=False, **kw):
    last=None
    for i in range(tries):
        try:
            r=requests.get(url, timeout=60, **kw)
            if r.status_code==200:
                if out:
                    os.makedirs(os.path.dirname(out), exist_ok=True)
                    open(out,'wb').write(r.content)
                return r.content if binary else r.text
            last=f"HTTP {r.status_code}"
        except Exception as e:
            last=repr(e)
        time.sleep(1.5*(i+1))
    raise RuntimeError(f"failed {url}: {last}")
def post(url, payload, tries=6, **kw):
    last=None
    for i in range(tries):
        try:
            r=requests.post(url, json=payload, timeout=60, **kw)
            if r.status_code==200: return r.json()
            last=f"HTTP {r.status_code}: {r.text[:200]}"
        except Exception as e:
            last=repr(e)
        time.sleep(1.5*(i+1))
    raise RuntimeError(f"POST failed {url}: {last}")
if __name__=="__main__":
    url, out = sys.argv[1], sys.argv[2]
    get(url, out)
    print("saved", out, os.path.getsize(out))
