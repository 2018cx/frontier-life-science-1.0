import pysam, gzip, io, requests, zlib, os
OUT='/app/analysis/out'

def header(url):
    r=requests.get(url,stream=True,timeout=60)
    d=zlib.decompressobj(16+zlib.MAX_WBITS); b=b''
    for ch in r.iter_content(4096):
        b += d.decompress(ch)
        if b'\n' in b:
            h=b.splitlines()[0].decode(); r.close(); return h
    raise RuntimeError('no header')

def extract(name,url,header_text):
    t=pysam.TabixFile(url,index=url+'.tbi')
    rows=[]
    for line in t.fetch('2',31200000,31600000): rows.append(line)
    with open(f'{OUT}/{name}_XDH_locus.tsv','w') as f:
        f.write(header_text+'\n')
        for r in rows: f.write(r+'\n')
    print(name,len(rows),header_text)

finn_base='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/'
for nct,ph in [('gout','M13_GOUT'),('gout_strict','GOUT_STRICT')]:
    url=finn_base+f'finngen_R12_{ph}.gz'
    extract(nct,url,header(url))
u='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90319001-GCST90320000/GCST90319906/harmonised/GCST90319906.h.tsv.gz'
extract('urate',u,header(u))
