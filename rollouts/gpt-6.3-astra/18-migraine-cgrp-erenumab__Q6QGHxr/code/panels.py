import fitz
from PIL import Image, ImageDraw
for name in ['pharm','clin']:
 d=fitz.open(name+'.pdf');images=[]
 for p in d:
  for i,im in enumerate(p.get_images()):
   if im[2]<200 or im[3]<120:continue
   pic=fitz.Pixmap(d,im[0]);key=f'{name}_{p.number+1}_{i}';pic.save('figures/'+key+'.png');images.append(key)
 print(len(images));s=Image.new('RGB',(900,140*((len(images)+4)//5)),'white');draw=ImageDraw.Draw(s)
 for i,key in enumerate(images):
  im=Image.open('figures/'+key+'.png');im.thumbnail((175,115));x=i%5*180;y=i//5*140;s.paste(im,(x,y));draw.text((x,y+115),key,fill='black')
 s.save(name+'.png')
