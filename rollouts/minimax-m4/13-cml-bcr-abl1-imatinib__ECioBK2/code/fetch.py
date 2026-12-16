#!/usr/bin/env python3
"""fetch.py URL [OUTFILE]  -- download over HTTPS using the patched resolver."""
import sys, os, time
sys.path.insert(0, "/app/analysis")
import netutil; netutil.install()
import requests

def get(url, out=None, headers=None, retries=4, timeout=120):
    h = {"User-Agent": "Mozilla/5.0 (evidence-rebuild; research script)"}
    if headers: h.update(headers)
    err = None
    for i in range(retries):
        try:
            r = requests.get(url, headers=h, timeout=timeout, stream=True)
            if r.status_code >= 400:
                err = f"HTTP {r.status_code}"
                time.sleep(2 + 2*i); continue
            if out:
                with open(out, "wb") as f:
                    for chunk in r.iter_content(1 << 16):
                        f.write(chunk)
                return r.status_code, os.path.getsize(out)
            return r.status_code, r.content
        except Exception as e:
            err = repr(e); time.sleep(2 + 2*i)
    raise RuntimeError(f"failed {url}: {err}")

if __name__ == "__main__":
    url = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else None
    code, val = get(url, out)
    if out: print(f"{code} {val} bytes -> {out}")
    else: print(f"{code} {len(val)} bytes")
