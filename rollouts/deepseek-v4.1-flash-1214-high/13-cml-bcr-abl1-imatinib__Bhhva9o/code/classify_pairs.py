from collections import Counter
import json,sys

def fa(p): return ''.join(x.strip() for x in open(p) if not x.startswith('>')).upper()
def kmers(s,k): return Counter(s[i:i+k] for i in range(len(s)-k+1))
K=21; MIN=int(sys.argv[3]) if len(sys.argv)>3 else 40
B=fa('analysis/sources/BCR_hg38_window.fa'); A=fa('analysis/sources/ABL1_hg38_window.fa')
b=kmers(B,K); a=kmers(A,K)
bo={k for k,v in b.items() if v==1 and a[k]==0}; ao={k for k,v in a.items() if v==1 and b[k]==0}
def fs(p):
 out={}
 with open(p) as f:
  while True:
   h=f.readline(); s=f.readline().strip().upper(); f.readline(); f.readline()
   if not h: break
   rid=h.split()[0]
   nb=sum(s[i:i+K] in bo for i in range(len(s)-K+1)); na=sum(s[i:i+K] in ao for i in range(len(s)-K+1))
   cat='both' if nb>=MIN and na>=MIN else 'BCR' if nb>=MIN else 'ABL' if na>=MIN else 'none'
   out[rid]=(cat,nb,na,s)
 return out
r1=fs(sys.argv[1]); r2=fs(sys.argv[2]); common=r1.keys()&r2.keys()
res=Counter()
ex=[]
for x in common:
 a1=r1[x][0];a2=r2[x][0]
 if (a1,a2) in [('BCR','ABL'),('ABL','BCR')]:
  res['cross_locus_pair']+=1
  if len(ex)<10: ex.append({'id':x,'R1':r1[x],'R2':r2[x]})
 elif a1!='none' or a2!='none': res['other_classified_pair']+=1
 else:res['unclassified_pair']+=1
print(json.dumps({'K':K,'min_unique_kmers':MIN,'common_pairs':len(common),'pair_classes':res,'examples':ex},default=str))
