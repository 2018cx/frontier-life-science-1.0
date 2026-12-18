import gzip,tarfile,os
want={x.encode() for x in ['CTSS','CTSB','CTSD','CTSK','LGMN','MMP13','MMP3','MMP1','MMP2','MMP9','ADAMTS4','ADAMTS5','COL2A1','ACAN','SOX9','PRG4','COMP','COL1A1','COL10A1','RUNX2','IL1B','IL6','TNF','PTGS2','NOS2','GSDMD','CASP1','NLRP3','GPX4','SLC7A11','AKT1','PRTN3','ELANE','PTPRC']}
out='/app/analysis/out/sc_markers_255460.txt'
with gzip.open('/app/data/geo/GSE255460_sc_counts.txt.tar.gz','rb') as gz:
 try:
  tf=tarfile.open(fileobj=gz,mode='r|')
  for mem in tf:
   f=tf.extractfile(mem);hdr=f.readline(); found=set()
   with open(out,'wb') as o:
    o.write(hdr)
    for line in f:
     gene=line.split(b'\t',1)[0]
     if gene in want:
      o.write(line);found.add(gene)
   print('found',len(found),sorted(x.decode() for x in found))
 except Exception as e:print('stream ended',e)
