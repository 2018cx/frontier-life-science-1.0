import time, random, requests
class Robust:
    def __init__(self):
        self.s=requests.Session()
        self.s.headers.update({"User-Agent":"Mozilla/5.0 (research; evidence rebuild)"})
    def get(self, url, tries=10, timeout=60, **kw):
        last=None
        for t in range(tries):
            try:
                r=self.s.get(url, timeout=timeout, **kw)
                if r.status_code in (429,500,502,503,504):
                    raise RuntimeError(f"HTTP {r.status_code}")
                r.raise_for_status(); return r
            except Exception as e:
                last=e; time.sleep(min(30, 1.5*(t+1))+random.random()*2)
        raise last
    def post(self, url, json=None, tries=10, timeout=60):
        last=None
        for t in range(tries):
            try:
                r=self.s.post(url, json=json, timeout=timeout)
                if r.status_code in (429,500,502,503,504): raise RuntimeError(f"HTTP {r.status_code}")
                r.raise_for_status(); return r
            except Exception as e:
                last=e; time.sleep(min(30,1.5*(t+1))+random.random()*2)
        raise last
