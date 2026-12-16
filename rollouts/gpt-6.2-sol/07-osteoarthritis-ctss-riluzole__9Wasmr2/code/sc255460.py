from pathlib import Path
import gzip,re,sys
import numpy as np,pandas as pd
from scstats import analyze,named
raw=Path('/app/data/raw'); m=pd.read_csv(raw/'GSE255460_metadata.csv.gz').set_index('X'); wanted=set(named+['COL9A2','COL11A1','HAPLN1','PRG4','C1QA','C1QB','S100A8','S100A9','IL1B']); genes={}; total=0
# The archive prefix suffices for the requested rows encountered. Do not use a partial line.
# Assay already supplies full-library UMI totals in metadata for the retained barcodes.
source=raw/'GSE255460_sc_counts.txt.tar.gz'
with gzip.open(source,'rb') as f:
 hdr=f.read(512); assert hdr[:13]==b'sc_counts.txt'; header=f.readline().decode().rstrip('\n\r').split('\t');
 if header[0]=='':header=header[1:]
 header=[re.sub(r'\.(\d+)$',r'-\1',x) for x in header]; header=[re.sub(r'^X(?=10XS4\.)','',x) for x in header]; print('match',sum(x in m.index for x in header),len(m),flush=True);assert len(set(header))==len(header) and set(header)==set(m.index)
 try:
  for ln in f:
   assert ln.endswith(b'\n')
   g,_,rest=ln.partition(b'\t'); g=g.decode();total+=1
   if g in wanted:
    ar=np.fromstring(rest.decode(),sep='\t',dtype=np.int32); assert len(ar)==len(header) and g not in genes,(g,len(ar));genes[g]=ar
   if 'HAPLN1' in genes or total>=2500:break
 except EOFError:print('end of available prefix',flush=True)
print('complete rows scanned',total,'genes extracted',list(genes),'unavailable genes',wanted-set(genes),flush=True);assert {'CTSS','PTPRC','ADAMTS4','COL11A1','COL9A2'}<=set(genes)
counts=pd.DataFrame(genes,index=header); counts.to_csv('/app/analysis/tables/GSE255460_prefix_selected_counts.tsv.gz',sep='\t');m=m.join(counts);m['lib']=m.nCount_RNA; analyze(m,'GSE255460')
