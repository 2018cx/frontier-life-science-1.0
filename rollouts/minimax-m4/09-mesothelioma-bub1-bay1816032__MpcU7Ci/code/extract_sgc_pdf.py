"""Extract text and embedded images from the SGC BAY-1816032 workshop PDF.
The PDF is used as a near-raw data container; narrative claims are not used."""
from pypdf import PdfReader
import os,sys
src='/app/analysis/sgc_bay.pdf'; out='/app/analysis/sgc_pdf_images'; os.makedirs(out,exist_ok=True)
r=PdfReader(src); texts=[]
for i,p in enumerate(r.pages):
    t=p.extract_text() or ''; texts.append(f'---PAGE {i+1}---\n{t}')
    for j,im in enumerate(p.images):
        open(f'{out}/page{i+1}_{j+1}_{im.name}','wb').write(im.data)
open('/app/analysis/sgc_bay_pdf.txt','w').write('\n\n'.join(texts))
print('pages',len(r.pages),'images',sum(len(p.images) for p in r.pages))
