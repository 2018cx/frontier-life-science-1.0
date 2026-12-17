from common import *
import pymupdf as fitz
from PIL import Image,ImageDraw
def crop(fn,page,box,name,scale=2.5):
 f=fitz.open(raw/(fn+'.pdf'));p=f[page-1];bounds=p.rect;clip=fitz.Rect(*[v*w for v,w in zip(box,[bounds.width,bounds.height]*2)]);pix=p.get_pixmap(matrix=fitz.Matrix(scale,scale),clip=clip);im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples);im.save(base/'figures'/(name+'.png'));return im
if __name__=='__main__':
 for f in raw.glob('*.pdf'):
  doc=fitz.open(f);print(f.name,len(doc));im=Image.new('RGB',(4*236,365*((len(doc)-2+3)//4)),'white');d=ImageDraw.Draw(im)
  for j in range(1,len(doc)-1):
   pix=doc[j].get_pixmap(matrix=fitz.Matrix(.46,.46));a=Image.frombytes('RGB',(pix.width,pix.height),pix.samples);a.thumbnail((230,340));x=(j-1)%4*236;y=(j-1)//4*365;im.paste(a,(x,y+15));d.text((x,y),str(j+1),fill='red')
  im.save(base/'figures'/(f.stem+'_check.png'))
