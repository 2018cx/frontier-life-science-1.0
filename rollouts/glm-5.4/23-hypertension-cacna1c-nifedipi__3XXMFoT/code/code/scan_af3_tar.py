"""Stream the AF3 reference tar (gzipped deposited mmCIF files) and find calcium-channel entries.
Reads tar from stdin; writes hits (decompressed mmCIF) to OUT dir and a log."""
import sys, tarfile, zlib, re, os, json
OUT='/app/data/raw/af3/hits'; os.makedirs(OUT,exist_ok=True)
t=tarfile.open(fileobj=sys.stdin.buffer,mode='r|')
kw=re.compile(rb'(calci(um|v)|dihydropyridine|nifedipine|nimodipine|amlodipine|clevidipine|felodipine|isradipine|nicardipine|nitrendipine|nisoldipine|lercanidipine|lacipidine|benidipine|cilnidipine|manidipine|barnidipine|PN200-110|azidopine|FTIDC)',re.I)
log=open('/app/analysis/logs/af3_scan.log','w')
n=0
for m in t:
    n+=1
    if not m.name.endswith('.cif.gz') or '/._' in m.name: continue
    raw=t.extractfile(m).read()
    parts=[]
    i=0
    # handle concatenated gzip members
    while i<len(raw):
        dobj=zlib.decompressobj(31)
        try: parts.append(dobj.decompress(raw[i:]))
        except zlib.error: break
        used=len(raw[i:])-len(dobj.unused_data)
        if used<=0: break
        i+=used
    txt=b''.join(parts)
    title=re.search(rb'_struct\.title\s+\'?([^\n\']+)',txt)
    title_s=title.group(1).decode(errors='replace') if title else ''
    if kw.search(title_s.encode()) or kw.search(txt[:20000]):
        pid=m.name.split('/')[-1][:4].upper()
        open(f'{OUT}/{pid}.cif','wb').write(txt)
        lig=re.findall(rb'^(\w{3,5})\s+((?:\(\s*[\w\.\-]+\s*\)+\s*)+)',txt,re.M)[:0]
        chem=re.findall(rb'_chem_comp\.id\s+(\w+)',txt)
        log.write(f"{pid}\t{m.name}\t{title_s[:120]}\tchem_ids={sorted(set(x.decode() for x in chem))[:60]}\n"); log.flush()
log.write(f"DONE scanned {n} members\n"); log.close()
