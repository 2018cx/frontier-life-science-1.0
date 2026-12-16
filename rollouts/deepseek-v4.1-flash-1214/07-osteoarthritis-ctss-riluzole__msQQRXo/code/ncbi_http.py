"""Use known NCBI front-door addresses because this container has no working external DNS."""
import socket, requests, time
_ORIG_GETADDRINFO = socket.getaddrinfo
_HOST_MAP = {
    'ftp.ncbi.nlm.nih.gov': '130.14.250.10',
    'ftp-trace.ncbi.nlm.nih.gov': '130.14.250.10',
    'sra-download.ncbi.nlm.nih.gov': '130.14.250.10',
}
def _getaddrinfo(host, port, *args, **kwargs):
    h = host.decode() if isinstance(host, bytes) else host
    if isinstance(h, str):
        if h in _HOST_MAP:
            host = _HOST_MAP[h]
        elif h.endswith('ncbi.nlm.nih.gov'):
            host = '130.14.29.110'
    return _ORIG_GETADDRINFO(host, port, *args, **kwargs)
socket.getaddrinfo = _getaddrinfo

def get(url, **kwargs):
    kwargs.setdefault('timeout', 60)
    last = None
    for i in range(5):
        try:
            r = requests.get(url, **kwargs)
            if r.status_code == 429:
                time.sleep(2 + 2*i)
                continue
            r.raise_for_status()
            return r
        except Exception as e:
            last = e
            time.sleep(1 + i)
    raise last
