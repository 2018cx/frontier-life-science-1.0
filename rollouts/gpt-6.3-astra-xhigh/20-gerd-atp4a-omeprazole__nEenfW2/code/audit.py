from crop import *
import numpy as np,gemmi
from Bio import Align,SeqIO
from scipy.stats import t
D=base/'figures'
# Prepare high-resolution regions for manual coordinate capture
panels=[('104_2_91',5,(.068,.49,.94,.91),'ratTab',0,0),('104_2_91',6,(.08,.405,.935,.92),'ratFig',0,460),('104_4_325',9,(.071,.075,.935,.48),'ions9',0,1020),('104_4_325',8,(.07,.264,.5,.805),'fluor8',705,0),('104_4_325',7,(.082,.288,.484,.608),'gsh6',705,585),('102_6_389',5,(.08,.36,.485,.666),'red5',705,936),('102_6_389',6,(.076,.075,.935,.445),'bypass6',0,1460),('92_1_39',6,(.085,.078,.484,.328),'ulc',705,1270),('104_4_325',5,(.084,.28,.485,.589),'time3',705,1545)]
im=Image.new('RGB',(1060,1910),'white');d=ImageDraw.Draw(im)
for f,p,b,n,x,y in panels:
 u=crop(f,p,b,n,1.55);print(n,u.size);im.paste(u,(x,y));d.text((x,y),n,fill='red')
im.save(D/'check_end.png')
for f,p,b in [('104_4_325',8,(20,376,262,622)),('104_2_91',5,(28,355,470,658)),('104_4_325',9,(27,273,456,335)),('104_4_325',7,(37,424,234,549))]:
 doc=fitz.open(raw/(f+'.pdf'));text=' '.join(doc[p-1].get_text(clip=fitz.Rect(*b)).split());print(f,p,re.sub('[^\x00-\x7Fμ±β°µ]+',' ',text)[:760])
# Actual author residue mapping by coordinate sequence. Exclude all nonpolymer atoms.
st=gemmi.read_structure(str(raw/'5YLU.cif'));chain=st[0][0];res=[r for r in chain if r.entity_type==gemmi.EntityType.Polymer]; seq=''.join(gemmi.find_tabulated_residue(r.name).one_letter_code for r in res);aln=Align.PairwiseAligner(mode='global',match_score=2,mismatch_score=-1,open_gap_score=-10,extend_gap_score=-.5)
for acc in ['P19156','P20648','P27112','P09626','P05023']:
 ref=str(SeqIO.read(raw/(acc+'.fasta'),'fasta').seq);al=aln.align(seq,ref)[0];print(acc,[(res[i].seqid.num,seq[i],int(j+1),ref[j],ref[j-4:j+5]) for i,j in al.indices.T if i>=0 and j>=0 and res[i].seqid.num in [813,822,892,120]])
for i in ['104_4_325','104_2_91','102_6_389','92_2_105','92_1_39']:
 doc=fitz.open(raw/(i+'.pdf'));print(i,[(p.number+1,len(re.findall('omepra',p.get_text(),re.I)),[x for x in ['carbachol','gastrin','bethanechol','pentagastrin','カルバコール','ガストリン','ベタネコール','acetylcholine','ヒスタミン'] if x in p.get_text().lower()]) for p in list(doc)[1:-1]])
print('trial attrition',126/167-(92+163-145)/163)
