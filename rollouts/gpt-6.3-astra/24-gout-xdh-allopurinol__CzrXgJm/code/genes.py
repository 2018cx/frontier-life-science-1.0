from regions import regions,lo
from pathlib import Path
from scipy.stats import norm,binomtest
from math import sqrt
hits=[]
for c,a,b in regions:
 if not Path('fin%d.tsv'%a).exists():print('missing',c,a);continue
 fin={(int(x[1]),*x[2:4]):x for x in map(str.split if False else lambda l:l.strip().split('\t'),open('fin%d.tsv'%a))};data=[]
 for x in map(str.split,open('pan%d.tsv'%a)):
  pos=int(x[1]);ref,alt=x[2:4]
  if not (a<=pos<=b and len(ref)==len(alt)==1 and x[37]=='false' and 0.01<float(x[13])<0.99):continue
  z=lo.convert_coordinate('chr'+str(c),pos-1)
  if len(z)!=1 or z[0][0]!='chr'+str(c) or z[0][2]!='+':continue
  y=fin.get((z[0][1]+1,ref,alt))
  if not y or abs(float(y[10])-float(x[13]))>.12:continue
  data.append((float(x[31]),pos,ref,alt,float(x[19]),float(x[25]),y[4],y[5],float(y[8]),float(y[9]),float(y[6]),float(x[13]),float(y[10])))
 print(c,a,len(data),max(data));v=max(data)
 if a==31557187:print('best gout',min(data,key=lambda x:x[10]))
 if v[0]>7.30103:hits.append(v)
print('concordant',sum(i[4]*i[8]>0 for i in hits),'of',len(hits),binomtest(sum(i[4]*i[8]>0 for i in hits),len(hits),alternative='greater').pvalue)
