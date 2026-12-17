from pathlib import Path
import requests,zipfile,io,re,zlib,struct
D=Path(__file__).resolve().parent/'data'
url='https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/CSV/Data/0000001_0001000.zip'
def ask(r):
 a=requests.get(url,headers={'Range':f'bytes={r}'},timeout=120);assert a.status_code==206;return a
last=ask('-160000');z=zipfile.ZipFile(io.BytesIO(last.content));info=next(k for k in z.infolist() if k.filename.split('/')[-1]=='501.csv.gz');print(info)
start=info.header_offset+int(last.headers['Content-Range'].split()[1].split('-')[0]);data=ask(f'{start}-{start+info.compress_size+4096}').content
assert data[:4]==b'PK\x03\x04';off=30+sum(struct.unpack('<HH',data[26:30]));m=data[off:off+info.compress_size];m=zlib.decompress(m,-15) if info.compress_type==8 else m;assert zlib.crc32(m)==info.CRC
(D/'501.csv.gz').write_bytes(m);print('downloaded',len(m))
