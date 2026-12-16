"""HTTP helper with the DNS patch installed."""
import sys, json, time
sys.path.insert(0, "/app/analysis")
import netutil
netutil.install()
import requests

S = requests.Session()
S.headers.update({"User-Agent": "evidence-rebuild/1.0 (python-requests)"})

def get(url, params=None, timeout=90, retries=3, **kw):
    last = None
    for i in range(retries):
        try:
            r = S.get(url, params=params, timeout=timeout, **kw)
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(2 + 3*i); last = r; continue
            return r
        except Exception as e:
            last = e; time.sleep(2 + 3*i)
    raise RuntimeError(f"GET failed {url}: {last}")

def post(url, json_body=None, timeout=90, retries=3, **kw):
    last = None
    for i in range(retries):
        try:
            r = S.post(url, json=json_body, timeout=timeout, **kw)
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(2 + 3*i); last = r; continue
            return r
        except Exception as e:
            last = e; time.sleep(2 + 3*i)
    raise RuntimeError(f"POST failed {url}: {last}")
