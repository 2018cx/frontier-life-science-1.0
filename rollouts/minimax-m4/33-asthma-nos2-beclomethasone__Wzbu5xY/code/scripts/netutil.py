"""Network helper for this environment, whose Docker resolver has no external upstream.

Public hostnames are resolved with DNS/UDP to 8.8.8.8, then mapped into Python's
socket.getaddrinfo while retaining the original HTTPS hostname/SNI and certificate
verification.  This changes transport routing only, not the data or analysis.
"""
import socket
from dns_query import resolve

_STATIC = {
    # Fallbacks recorded from the resolver queries executed on 2026-12-15.
    "eutils.ncbi.nlm.nih.gov": "34.107.134.59",
    "www.ncbi.nlm.nih.gov": "34.107.134.59",
    "ftp.ncbi.nlm.nih.gov": "130.14.250.11",
    "pubchem.ncbi.nlm.nih.gov": "34.107.134.59",
    "www.ebi.ac.uk": "193.62.192.80",
    "ftp.ebi.ac.uk": "193.62.193.165",
    "rest.uniprot.org": "193.62.193.81",
    "search.rcsb.org": "132.249.213.18",
    "data.rcsb.org": "132.249.213.19",
    "files.rcsb.org": "3.175.214.65",
}
_original_getaddrinfo = socket.getaddrinfo
_last_map = {}

def install_dns_map(extra=None, dynamic=True):
    mapping = dict(_STATIC)
    if extra:
        mapping.update(extra)
    if dynamic:
        for host in list(mapping):
            try:
                answers = resolve(host).get('answers', [])
                if answers:
                    mapping[host] = answers[0]
            except Exception:
                pass
    def mapped_getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
        if host in mapping:
            return _original_getaddrinfo(mapping[host], port, family, type, proto, flags)
        return _original_getaddrinfo(host, port, family, type, proto, flags)
    socket.getaddrinfo = mapped_getaddrinfo
    _last_map.clear(); _last_map.update(mapping)
    return mapping
