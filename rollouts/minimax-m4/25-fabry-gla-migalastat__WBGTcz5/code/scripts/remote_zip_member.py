#!/usr/bin/env python3
"""Extract one member from a remote ZIP using HTTP range requests.

The NCBI BioAssay archives are large, so this reads the ZIP central directory
and only the requested member rather than downloading the whole archive.
"""
import argparse, struct, subprocess, sys, zlib, os, importlib.util
spec=importlib.util.spec_from_file_location('dns_fetch','/app/analysis/scripts/dns_fetch.py')
dns=importlib.util.module_from_spec(spec); spec.loader.exec_module(dns)

def fetch_range(url,start,end,out):
    from urllib.parse import urlsplit
    u=urlsplit(url); host=u.hostname; port=u.port or (443 if u.scheme=='https' else 80)
    ips=dns.resolve(host)
    cmd=['curl','--silent','--show-error','--fail','--max-time','600','--resolve',f'{host}:{port}:{ips[0]}',
         '--header',f'Range: bytes={start}-{end}','--output',out,url]
    for _ in range(5):
        p=subprocess.run(cmd)
        if p.returncode==0: return
    raise RuntimeError(f'range fetch failed {start}-{end}')

def content_length(url):
    from urllib.parse import urlsplit
    u=urlsplit(url); host=u.hostname; port=u.port or 443
    ips=dns.resolve(host)
    p=subprocess.run(['curl','--silent','--show-error','--head','--max-time','120','--resolve',f'{host}:{port}:{ips[0]}',url],capture_output=True,text=True)
    for line in p.stdout.splitlines():
        if line.lower().startswith('content-length:'): return int(line.split(':',1)[1])
    raise RuntimeError('no content-length: '+p.stdout+p.stderr)

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('url'); ap.add_argument('member'); ap.add_argument('-o','--output',required=True); ap.add_argument('--list',action='store_true')
    a=ap.parse_args(); n=content_length(a.url)
    tail_len=min(n,131072); tmp='/tmp/remotezip_tail.bin'; fetch_range(a.url,n-tail_len,n-1,tmp); tail=open(tmp,'rb').read()
    pos=tail.rfind(b'PK\x05\x06')
    if pos<0: raise RuntimeError('EOCD not found')
    (_,_,_,_,total,cd_size,cd_off,_)=struct.unpack('<4sHHHHIIH',tail[pos:pos+22])
    if cd_off==0xffffffff or cd_size==0xffffffff: raise RuntimeError('ZIP64 unsupported')
    tmp2='/tmp/remotezip_cd.bin'; fetch_range(a.url,cd_off,cd_off+cd_size-1,tmp2); cd=open(tmp2,'rb').read()
    entries={}; i=0
    while i<len(cd):
        if cd[i:i+4]!=b'PK\x01\x02': break
        vals=struct.unpack('<4sHHHHHHIIIHHHHHII',cd[i:i+46])
        comp_method=vals[4]; comp_size=vals[8]; uncomp_size=vals[9]; name_len=vals[10]; extra_len=vals[11]; comment_len=vals[12]; local_off=vals[16]
        name=cd[i+46:i+46+name_len].decode('utf-8')
        entries[name]=(comp_method,comp_size,uncomp_size,local_off)
        i+=46+name_len+extra_len+comment_len
    if a.list:
        for k,v in entries.items(): print(k,v)
        return
    if a.member not in entries:
        raise SystemExit('member not found; candidates: '+', '.join(k for k in entries if a.member in k)[:2000])
    method,csize,usize,off=entries[a.member]
    tmp3='/tmp/remotezip_local.bin'; fetch_range(a.url,off,off+30+512-1,tmp3); lh=open(tmp3,'rb').read()
    if lh[:4]!=b'PK\x03\x04': raise RuntimeError('bad local header')
    name_len,extra_len=struct.unpack('<HH',lh[26:30]); data_start=off+30+name_len+extra_len
    tmp4='/tmp/remotezip_data.bin'; fetch_range(a.url,data_start,data_start+csize-1,tmp4); data=open(tmp4,'rb').read()
    if method==0: raw=data
    elif method==8: raw=zlib.decompress(data,-15)
    else: raise RuntimeError(f'unsupported compression {method}')
    if len(raw)!=usize: raise RuntimeError(f'size mismatch {len(raw)} != {usize}')
    open(a.output,'wb').write(raw)
    print(f'extracted {a.member}: {len(raw)} bytes from compressed {csize} bytes')
if __name__=='__main__': main()
