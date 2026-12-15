import time, json, urllib.request, urllib.error, ssl, os

CACHE = os.path.join(os.path.dirname(__file__), 'cache')
os.makedirs(CACHE, exist_ok=True)

def get(url, tries=6, timeout=45, as_json=True):
    key = (url.replace('https://','').replace('http://','').replace('/','_').replace('?','_').replace('=','_').replace(':','_'))[:180]
    path = os.path.join(CACHE, key)
    if os.path.exists(path):
        raw = open(path,'rb').read()
    else:
        last = None
        for i in range(tries):
            try:
                req = urllib.request.Request(url, headers={'User-Agent':'Mozilla/5.0 proof-analysis'})
                with urllib.request.urlopen(req, timeout=timeout) as r:
                    raw = r.read()
                open(path,'wb').write(raw)
                break
            except Exception as e:
                last = e
                time.sleep(1.5*(i+1))
        else:
            raise last
    return json.loads(raw.decode()) if as_json else raw
