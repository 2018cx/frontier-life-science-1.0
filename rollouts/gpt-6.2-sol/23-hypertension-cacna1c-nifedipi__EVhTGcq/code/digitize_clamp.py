from pathlib import Path
import io
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from PIL import Image
import pymupdf
from Bio import SeqIO
p=Path('data/raw')
for s in SeqIO.parse(p/'tang_constructs.gb','genbank'):
 print('construct',s.id,s.annotations['organism'],s.description)
doc=pymupdf.open(p/'tang_thesis.pdf'); pg=doc[117]; img=doc.extract_image(pg.get_images()[0][0]); a=np.asarray(Image.open(io.BytesIO(img['image'])).convert('L'))
# Figure 3.2C, solid circles (Cav1.2). Anchor to two major x ticks and the
# 0 and 100% y ticks. Select the contiguous dark disc, excluding lines/whiskers.
xanchors=[174,450]; y0,y100=676,444
marks=[(174,664),(214,627),(229,618),(268,521),(284,504),(339,474),(395,465)]
out=[]
for x,yguess in marks:
 scores=(a[yguess-8:yguess+9,x-2:x+3]<145).sum(axis=1); rows=np.flatnonzero(scores>=3)+yguess-8
 y=rows.mean(); lg=0+(x-xanchors[0])*5/(xanchors[1]-xanchors[0]); nM=10**lg; block=(y0-y)/(y0-y100)
 out.append((x,y,nM,block))
t=pd.DataFrame(out,columns=['x_px','y_px','dose_nM','fraction_blocked']);t.to_csv('analysis/tables/digitized_cav12.tsv',sep='\t',index=False);print(t.to_string(index=False))
def hill(d,m,k,h):return m/(1+(k/d)**h)
for option in ('all','exclude_highest','max_fixed_1'):
 v=t if option!='exclude_highest' else t.iloc[:-1]
 if option=='max_fixed_1':
  q,_=curve_fit(lambda d,k,h:hill(d,1,k,h),v.dose_nM,v.fraction_blocked,p0=[20,1],bounds=([.1,.1],[10000,5]));q=np.r_[1,q]
 else:q,_=curve_fit(hill,v.dose_nM,v.fraction_blocked,p0=[.9,20,1],bounds=([.5,.1,.1],[1.05,10000,5]));
 print(option,'maximum, half-max nM, Hill slope',q,'fraction RMS',np.sqrt(np.mean((hill(v.dose_nM,*q)-v.fraction_blocked)**2)))
# Verify accession alignment to the human alpha-1C structural construct.
from structure import cif,seq,aln
rat=next(SeqIO.parse(p/'tang_constructs.gb','genbank')); rat_aa=next(f.qualifiers['translation'][0] for f in rat.features if f.type=='CDS')
human=seq(cif('8WE8')); mp=aln(rat_aa,human); print('rat to human, aligned, identical',len(mp),sum(rat_aa[int(i)-1]==human[int(j)-1] for i,j in mp.items()))
