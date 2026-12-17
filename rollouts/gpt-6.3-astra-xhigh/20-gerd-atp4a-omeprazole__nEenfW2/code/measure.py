from crop import *
import numpy as np,pandas as pd
from scipy.stats import t
D=base/'figures'
rows=[]
# Pixel centres in a fixed rendition of the montage produced by audit.py. Only B panels for drug contrasts.
u=Image.open(D/'check_end.png').resize((870,1568));u.save(D/'digitized_source.png');dots=ImageDraw.Draw(u)
def series(name,scale,y0,yt,conditions,points):
 for k,(x,y) in zip(conditions,points):
  v=(y0-y)*scale/(y0-yt);rows.append((name,k,x,y,y0,yt,scale,v,3*scale/abs(y0-yt)));dots.ellipse((x-3,y-3,x+3,y+3),outline='red',width=1)
series('104_4_325_F9B_valinomycin_pct',100,1061,884,[10,30,100],[(329,977),(390,994),(457,1019)])
series('104_4_325_F9B_nigericin_pct',100,1061,884,[10,30,100],[(329,884),(390,885),(457,924)])
series('104_4_325_F8B_end_signal',100,228,73,[0,10,30,100],[(819,219),(819,196),(819,154),(819,135)])
series('104_4_325_F8B_initial_signal',100,228,73,['common','nadir_range1','nadir_range2'],[(601,117),(617,204),(630,214)])
series('104_4_325_F3B_4uM_pct',100,1500,1351,[0,5,10,30,60],[(628,1350),(644,1353),(661,1360),(725,1443),(821,1487)])
series('104_4_325_F6B_GSH_pct',100,708,561,['pH7_60','pH5_60','pH2.2_60'],[(753,569),(753,646),(754,695)])
series('102_6_389_F5B_reductant_pct',100,975,814,['100uM_0','100uM_1h_DTT10','100uM_1h_DTT30','300uM_0','300uM_1h_DTT10','300uM_1h_DTT30'],[(670,934),(722,854),(722,835),(670,975),(722,934),(722,921)])
series('102_6_389_F6B_db_cAMP_ratio',400,1437,1232,['vehicle60','0.3uM_60','0.5uM_60','vehicle120','0.3uM_120','0.5uM_120','vehicle180','0.3uM_180','0.5uM_180'],[(402,1290),(402,1374),(402,1404),(448,1275),(448,1391),(448,1414),(492,1318),(492,1406),(492,1422)])
series('104_2_91_F5_enzyme',100,715,524,['control','lemino100','ome60'],[(190,561),(259,605),(330,640)])
series('104_2_91_F5_acid',200,715,524,['control','lemino100','ome60'],[(215,555),(284,617),(355,647)])
series('92_1_39_F5_stomach_mm2',4,1139,1073,['control','ome1','ome10','ome100'],[(638,1084),(670,1084),(695,1098),(713,1107)])
series('92_1_39_F5_duodenum_mm2',4,1222,1156,['control','ome1','ome10','ome100'],[(638,1175),(670,1175),(695,1198),(713,1204)])
u.save(D/'digitized_overlay.png');df=pd.DataFrame(rows,columns=['panel','condition','x','y','zero','tick','scale','estimate','delta3px']);df.to_csv(tab/'points.csv',index=False);print(df[['panel','condition','estimate','delta3px']].round(2).to_string(index=False));
for k,s in df.groupby('panel'):
 if 'F5_' in k or 'ratio' in k:print(k,'relative losses',np.round(100*(1-s.estimate.values/s.estimate.iloc[0]),2))
# Table 1C, independent treatment groups, supplied SEM
for g,c,e,o,se in [('enzyme',44.3,5.2,23.6,3.7),('acid',105.1,26.8,73.2,19.5)]:
 dfw=6*(e*e+se*se)**2/(e**4+se**4);err=t.ppf(.975,dfw)*np.hypot(e,se);print('T1C',g,'mean±SEM',c,e,o,se,'n=7','% reduction',100*(1-o/c),'delta',o-c,'Welch95',o-c-err,o-c+err)
# Candidate agonist-specific source panels (only graph / table regions are used)
for f in ['102_6_389','108_6_333','95_5_247']:
 doc=fitz.open(raw/(f+'.pdf'))
 for p in list(doc)[1:-1]:
  for b in p.get_text('blocks'):
   text=' '.join(b[4].split())
   if ('Fig.' in text or 'Table' in text) and ('pentagastrin' in text or 'carbachol' in text or (f=='108_6_333' and p.number>=6) or (f=='102_6_389' and p.number>=5)) and not re.search('[ぁ-んァ-ン一-龥]',text):print(f,p.number+1,[int(v) for v in b[:4]],text[:380])
# build second audit montage
im=Image.new('RGB',(1590,1740),'white');d=ImageDraw.Draw(im)
for name,x,y,w,h in [('rabbit',0,0,750,602),('table',764,0,820,1320)]:
 a=Image.open(D/(name+'.png'));a.thumbnail((w,h));im.paste(a,(x,y))
for f,p,b,n,x,y,w,h in [('102_6_389',7,(.065,.06,.93,.95),'potential_gastrin',0,610,715,710),('108_6_333',8,(.095,.16,.91,.903),'challenge',0,1320,450,408),('92_1_39',4,(.18,.055,.82,.64),'histamine',462,1320,505,410),('104_4_325',7,(.075,.32,.49,.79),'legend',986,1320,405,410)]:
 a=crop(f,p,b,n,2);a.thumbnail((w,h));im.paste(a,(x,y));d.text((x,y),n,fill='red')
im.save(D/'secondary.png')
