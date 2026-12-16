import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import net, requests
UA = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) research"}
def get(url, tries=5, timeout=90, **kw):
    kw.setdefault("headers", UA)
    last = None
    for k in range(tries):
        try:
            r = requests.get(url, timeout=timeout, **kw)
            if r.status_code in (429, 500, 502, 503, 504):
                last = f"HTTP {r.status_code}"; time.sleep(3+3*k); continue
            return r
        except Exception as e:
            last = f"{type(e).__name__}: {str(e)[:100]}"
            net._CACHE.clear()
            time.sleep(2+3*k)
    raise RuntimeError(f"failed {url}: {last}")
def head(url, **kw):
    kw.setdefault("headers", UA)
    return requests.head(url, timeout=60, allow_redirects=True, **kw)
