from pathlib import Path
from collections import Counter
import sys,json,math
K=int(sys.argv[3]) if len(sys.argv)>3 else 21
MIN=int(sys.argv[4]) if len(sys.argv)>4 else 3

def fa(p):
 return ''.join(x.strip() for x in open(p) if not x.startswith('>')).upper()
B=fa('analysis/sources/BCR_hg38_window.fa'); A=fa('analysis/sources/ABL1_hg38_window.fa')
def kmers(s,k=K): return Counter(s[i:i+k] for i in range(len(s)-k+1))
b=kmers(B); a=kmers(A)
# only kmers observed exactly once in the whole pair of target windows
bo={k:v for k,v in b.items() if v==1 and a[k]==0}; ao={k:v for k,v in a.items() if v==1 and b[k]==0}
print(json.dumps({'K':K,'BCR_unique_kmers':len(bo),'ABL1_unique_kmers':len(ao)}))
n=both=bcronly=ablonly=0; examples=[]
with open(sys.argv[1]) as f:
 while True:
  h=f.readline(); s=f.readline().strip().upper(); p=f.readline(); q=f.readline()
  if not h: break
  if len(s)<K: continue
  n+=1; nb=sum(s[i:i+K] in bo for i in range(len(s)-K+1)); na=sum(s[i:i+K] in ao for i in range(len(s)-K+1))
  if nb>=MIN: bcronly+=1
  if na>=MIN: ablonly+=1
  if nb>=MIN and na>=MIN:
   both+=1
   if len(examples)<10: examples.append({'id':h.split()[0],'seq':s,'BCR_unique_hits':nb,'ABL1_unique_hits':na})
print(json.dumps({'reads':n,'BCR1_only':bcronly,'ABL_only':ablonly,'BCR1_and_ABL1':both,'examples':examples}))
