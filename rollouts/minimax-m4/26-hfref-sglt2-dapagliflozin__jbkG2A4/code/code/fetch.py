import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import net  # patches DNS
import requests

UA = {"User-Agent": "Mozilla/5.0 (research; target-assessment)"}

def get(url, **kw):
    kw.setdefault("timeout", 60)
    kw.setdefault("headers", UA)
    return requests.get(url, **kw)

if __name__ == "__main__":
    urls = sys.argv[1:]
    for u in urls:
        try:
            r = get(u, timeout=30)
            print(f"{r.status_code} {len(r.content)}B {u}")
        except Exception as e:
            print(f"ERR {type(e).__name__} {str(e)[:120]} {u}")
