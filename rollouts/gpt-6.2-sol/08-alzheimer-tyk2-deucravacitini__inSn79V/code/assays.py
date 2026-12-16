from io import BytesIO
from pathlib import Path
import re
import pandas as pd
from pypdf import PdfReader
from PIL import Image,ImageOps
from rapidocr_onnxruntime import RapidOCR

p=PdfReader('data/ema.pdf')
s=p.pages[72].extract_text().replace('\n',' ')
vals=re.search(r'had an IC50 of ([\d.]+) nM and a KD of ([\d.]+) nM for the interaction with TYK2 pseudokinase\s+compared to an IC50 = ([\d.]+) nM and a KD of ([\d.]+) nM',s)
tyk_ic,tyk_k,jak_ic,jak_k=map(float,vals.groups()); print('EMA PDF p73 cell-free data TYK2 IC50, KD, JAK1 IC50, KD (nM):',*vals.groups()); print('JAK1/TYK2 IC50 ratio',jak_ic/tyk_ic,'KD ratio',jak_k/tyk_k)
img=Image.open(BytesIO(p.pages[73].images[1].data)); img=img.resize(tuple(i*2 for i in img.size)); img.save('analysis/figures/ema_page74_1.png')
o=RapidOCR(intra_op_num_threads=1,inter_op_num_threads=1)
rows=[]
for stimulus, kinases, lo,hi,exp in [('IFN-alpha','TYK2/JAK1',112,155,5),('IL-23','TYK2/JAK2',165,212,8),('IL-2','JAK1/JAK3',215,264,1886)]:
 crop=ImageOps.autocontrast(img.crop((620,lo,795,hi)).convert('L').resize((1050,6*(hi-lo)))); read,_=o(crop); print(stimulus,'OCR',[(text,round(conf,3)) for _,text,conf in read]);
 digits=''.join(re.sub(r'[^0-9]','',text) for _,text,_ in read); n=int(digits)
 if stimulus=='IL-2':
  full,_=o(img); match=[text for box,text,_ in full if 625<box[0][0]<725 and 215<box[0][1]<260]; print('IL-2 full table OCR',match); n=int(re.sub('[^0-9]','',''.join(match)))
  assert f'IC50 = {n} nM' in p.pages[73].extract_text().replace('\n',' ')
 assert n==exp; rows.append((stimulus,kinases,n))
tab=pd.DataFrame(rows,columns=['stimulus','pathway_kinases','IC50_nM']); print(tab.to_string(index=False)); print('IL-2 / IFN-alpha:',rows[2][2]/rows[0][2],'; IL-2 / IL-23:',rows[2][2]/rows[1][2]); tab.to_csv('analysis/tables/kit225.tsv',sep='\t',index=False)
