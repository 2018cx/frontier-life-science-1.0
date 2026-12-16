from pathlib import Path
import struct,zlib,requests,time,hashlib
p=Path(__file__).parent/'raw'
u='https://ftp.pride.ebi.ac.uk/pride/data/archive/2017/12/PXD005336/Baricitinib_txt.zip'
def fetch(a,b):
    key=f'bytes={a}-{b}'
    for attempt in range(5):
        try:
            with requests.get(u+f'?range={a}-{b}',headers={'Range':key,'Accept-Encoding':'identity'},stream=True,timeout=30) as r:
                print(r.status_code,r.headers.get('Content-Range'),flush=True)
                if r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {a}-{b}/'): return r.content
        except requests.RequestException as e: print(e,flush=True)
        time.sleep(2)
    raise RuntimeError(key)
tail=(p/'baricitinib_zip_tail.bin').read_bytes(); start=tail.find(b'PK\x01\x02')
while tail[start:start+4]==b'PK\x01\x02':
    inf=struct.unpack_from('<4s6H3I5H2I',tail,start); crc,sz,usz=inf[7:10]; n,x,c=inf[10:13]; name=tail[start+46:start+46+n].decode(); start+=46+n+x+c
    if name.split('/')[-1] not in ['proteinGroups.txt','peptides.txt']:continue
    dest=p/('Baricitinib_'+name.split('/')[-1]);
    if dest.is_file(): continue
    offset=inf[-1]; data=fetch(offset,offset+sz+1023)
    assert data[:4]==b'PK\x03\x04'; n,x=struct.unpack_from('<2H',data,26); t=zlib.decompress(data[30+n+x:30+n+x+sz],-15); assert len(t)==usz and zlib.crc32(t)==crc
    dest.write_bytes(t);print(dest.name,len(t),hashlib.sha256(t).hexdigest(),flush=True)
