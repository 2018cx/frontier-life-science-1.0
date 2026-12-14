import requests, time, os, sys
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
S=requests.Session()
S.headers.update({"User-Agent":"Mozilla/5.0 (research)"})
S.mount("https://", HTTPAdapter(max_retries=Retry(total=8, backoff_factor=1.2,
    status_forcelist=[429,500,502,503,504], allowed_methods=["GET","POST"])))
def fetch(url, path=None, as_text=False, tries=10):
    last=None
    for a in range(tries):
        try:
            r=S.get(url, timeout=180)
            if r.status_code==200 and r.content:
                if path:
                    os.makedirs(os.path.dirname(path), exist_ok=True)
                    mode="w" if as_text else "wb"
                    open(path,mode).write(r.text if as_text else r.content)
                return r.text if as_text else r.content
            last=f"HTTP {r.status_code}"
        except Exception as e:
            last=repr(e)
        time.sleep(min(2+a*1.5, 12))
    raise RuntimeError(f"failed {url}: {last}")
if __name__=="__main__":
    url, path = sys.argv[1], sys.argv[2]
    n=len(fetch(url,path)); print(path,n,"bytes")
