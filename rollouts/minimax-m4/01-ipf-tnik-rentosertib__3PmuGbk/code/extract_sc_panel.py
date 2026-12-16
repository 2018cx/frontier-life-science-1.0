#!/usr/bin/env python3
"""Stream the 1.08 GB GSE135893 MatrixMarket file with gzip+awk and retain a gene panel."""
import gzip,subprocess,os
ROOT='/app/data/raw/geo'; OUT='/app/data/raw/geo/GSE135893_panel_counts.tsv'
genes=['TNIK','COL1A1','COL1A2','COL3A1','ACTA2','CTGF','FN1','POSTN','CTHRC1','HAS1','FAP','PDGFRA','TAGLN']
with gzip.open(f'{ROOT}/GSE135893_genes.tsv.gz','rt') as fh:
    names=[x.rstrip('\n') for x in fh]
idx={names.index(g)+1:g for g in genes}
pairs=','.join(f'{i}:{g}' for i,g in idx.items())
awk=f'''BEGIN {{ n=split("{pairs}",a,","); for(i=1;i<=n;i++){{ split(a[i],b,":"); t[b[1]]=b[2] }} }}
/^%/ {{ next }}
!dims {{ print "dimensions",$1,$2,$3 > "/dev/stderr"; dims=1; next }}
($1 in t) {{ print $1 "\\t" $2 "\\t" $3 "\\t" t[$1] }}'''
tmp=OUT+'.body'
with open(tmp,'w') as out:
    p1=subprocess.Popen(['gzip','-cd',f'{ROOT}/GSE135893_matrix.mtx.gz'],stdout=subprocess.PIPE)
    p2=subprocess.Popen(['awk',awk],stdin=p1.stdout,stdout=out,stderr=subprocess.PIPE,text=True)
    p1.stdout.close(); err=p2.communicate()[1]; rc1=p1.wait(); rc2=p2.returncode
if rc1 or rc2: raise SystemExit(f'gzip rc={rc1}, awk rc={rc2}: {err}')
with open(OUT,'wb') as out, open(tmp,'rb') as body:
    out.write(b'row\tcol\tcount\tgene\n')
    while True:
        chunk=body.read(1024*1024)
        if not chunk: break
        out.write(chunk)
os.remove(tmp)
print(err.strip()); print('wrote',OUT,os.path.getsize(OUT),flush=True)
