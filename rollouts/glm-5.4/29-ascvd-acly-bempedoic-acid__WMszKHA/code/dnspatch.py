# usage: python3 /app/analysis/dnspatch.py -m pip install pkg   (routes DNS through UDP 8.8.8.8)
import sys; sys.path.insert(0, "/app/analysis"); import net, socket
_orig = socket.getaddrinfo
def gai(host, *a, **k):
    try: return _orig(host, *a, **k)
    except socket.gaierror:
        ip = net.resolve(host); return [(socket.AF_INET, socket.SOCK_STREAM, 6, "", (ip, a[0] if a else 0))]
socket.getaddrinfo = gai
sys.argv = sys.argv[2:]
import runpy; runpy.run_module(sys.argv[0].replace("-", ""), run_name="__main__")
