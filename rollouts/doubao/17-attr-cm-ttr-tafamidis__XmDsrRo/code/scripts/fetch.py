import sys, time, urllib.request, json, os
def fetch(url, out=None, tries=5, headers=None):
    h={"User-Agent":"Mozilla/5.0 evidence-rebuild/1.0"}
    if headers: h.update(headers)
    last=None
    for i in range(tries):
        try:
            req=urllib.request.Request(url, headers=h)
            with urllib.request.urlopen(req, timeout=60) as r:
                data=r.read()
            if out:
                _d=os.path.dirname(out); os.makedirs(_d, exist_ok=True) if _d else None
                open(out,"wb").write(data)
            return data
        except Exception as e:
            last=e; time.sleep(2+2*i)
    raise RuntimeError(f"failed {url}: {last}")
if __name__=="__main__":
    url=sys.argv[1]; out=sys.argv[2] if len(sys.argv)>2 else None
    d=fetch(url,out)
    if not out: sys.stdout.buffer.write(d)
