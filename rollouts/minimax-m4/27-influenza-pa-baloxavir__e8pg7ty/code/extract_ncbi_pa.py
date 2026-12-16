#!/usr/bin/env python3
"""Extract full-length influenza A/B PA candidates from the NCBI Influenza FTP FASTA.
Header text is only a candidate filter; sequence similarity to PA references decides inclusion."""
import gzip,re,sys
from pathlib import Path
refs={}
for f in ['uniprot/C3W5S0.fasta','uniprot/Q5V8Z9.fasta']:
    lines=Path(f).read_text().splitlines(); refs[f]=''.join(lines[1:])
kmers={k:set(v[:80][i:i+3] for i in range(len(v[:80])-2)) for k,v in refs.items()}
pat=re.compile(r'polymerase acidic|polymerase \(acidic\)|\bPA\b|polymerase 3',re.I)
orgpat=re.compile(r'\[(Influenza [AB] virus[^\]]*)\]',re.I)
out=open('ncbi/pa_candidates.tsv','w')
out.write('accession\tdescription\torganism\tlength\tsequence\n')
n=0; kept=0; by={}
with gzip.open('ncbi/influenza.faa.gz','rt') as fh:
    h=None; seq=[]
    def emit():
        global n,kept
        if h is None: return
        n+=1; s=''.join(seq)
        if not (680 <= len(s) <= 760): return
        if 'PA-X' in h or 'PA X' in h: return
        m=orgpat.search(h)
        if not m: return
        org=m.group(1)
        if not pat.search(h.split('[',1)[0]): return
        k3=set(s[:80][i:i+3] for i in range(len(s[:80])-2))
        scores={k:len(k3 & v) for k,v in kmers.items()}
        best=max(scores,key=scores.get)
        if scores[best] < 8: return
        typ='A' if 'Influenza A' in org else 'B'
        acc=h.split('|')[3] if len(h.split('|'))>3 else h.split()[0]
        desc=h.split('|')[-1].split('[',1)[0]
        out.write('\t'.join([acc,desc,org,str(len(s)),s])+'\n')
        kept+=1; by[typ]=by.get(typ,0)+1
    for line in fh:
        if line.startswith('>'):
            emit(); h=line[1:].strip(); seq=[]
        else: seq.append(line.strip())
    emit()
out.close()
print('records_seen',n,'kept',kept,'by_type',by)
