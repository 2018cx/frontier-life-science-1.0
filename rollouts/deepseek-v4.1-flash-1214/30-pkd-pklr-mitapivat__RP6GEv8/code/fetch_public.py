#!/usr/bin/env python3
"""Fetch a public HTTP(S) URL by resolving its hostname with public DNS.
Only downloads the exact response; no transformations."""
import sys, subprocess, urllib.parse, os
from resolve_public import resolve

def fetch(url, out, data=None, header=None, timeout=120):
    u=urllib.parse.urlsplit(url); host=u.hostname; port=u.port or (443 if u.scheme=='https' else 80)
    ips=resolve(host)
    last=None
    for ip in ips:
        cmd=['curl','-sS','-L','--fail','--connect-timeout','10','--max-time',str(timeout),
             '--resolve',f'{host}:{port}:{ip}','-o',out]
        if data: cmd += ['--data-binary',data]
        if header: cmd += ['-H',header]
        cmd += [url]
        p=subprocess.run(cmd,capture_output=True,text=True)
        if p.returncode==0:
            print(f'OK {url} -> {out} ({os.path.getsize(out)} bytes) via {ip}')
            return
        last=(ip,p.stderr.strip())
    raise RuntimeError(f'fetch failed: {url}: {last}')
if __name__=='__main__':
    fetch(sys.argv[1],sys.argv[2],sys.argv[3] if len(sys.argv)>3 else None, sys.argv[4] if len(sys.argv)>4 else None)
