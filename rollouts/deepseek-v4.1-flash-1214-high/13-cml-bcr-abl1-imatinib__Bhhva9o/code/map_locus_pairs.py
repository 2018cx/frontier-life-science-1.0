from collections import Counter,defaultdict
import sys,json
K=int(sys.argv[3]) if len(sys.argv)>3 else 21
MIN=int(sys.argv[4]) if len(sys.argv)>4 else 15

def fa(p): return ''.join(x.strip() for x in open(p) if not x.startswith('>')).upper()
def rc(s): return s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
def kmers_pos(s,k): return Counter(s[i:i+k] for i in range(len(s)-k+1)), {s[i:i+k]:i for i in range(len(s)-k+1)}
B=fa('analysis/sources/BCR_hg38_window.fa'); A=fa('analysis/sources/ABL1_hg38_window.fa')
cb,pb=kmers_pos(B,K); ca,pa=kmers_pos(A,K)
Bmap={k:pb[k] for k,c in cb.items() if c==1 and ca[k]==0}
Amap={k:pa[k] for k,c in ca.items() if c==1 and cb[k]==0}
def best(s,mp):
 best=(0,0,0,0,0) # score,span,diag,start,end
 for seq,ori in ((s,'f'),(rc(s),'r')):
  d=defaultdict(lambda:[0,10**9,-1])
  for i in range(len(seq)-K+1):
   k=seq[i:i+K]
   if k in mp:
    x=d[mp[k]-i]; x[0]+=1; x[1]=min(x[1],i); x[2]=max(x[2],i)
  for diag,(score,lo,hi) in d.items():
   span=hi-lo+K
   z=(score,span,diag,lo,hi,ori)
   if z[:2]>best[:2]: best=z
 return best
def fq(p):
 out={}
 with open(p) as f:
  while True:
   h=f.readline();s=f.readline().strip().upper();f.readline();f.readline()
   if not h:break
   if len(s)>=K:
    b=best(s,Bmap); a=best(s,Amap)
    # assign only if strong coherent unique alignment and at least double runner-up
    if max(b[0],a[0])>=MIN and max(b[0],a[0])>=2*min(b[0],a[0]):
     out[h.split()[0]]=('BCR' if b[0]>a[0] else 'ABL',b,a,s)
 return out
r1=fq(sys.argv[1]); r2=fq(sys.argv[2]); common=r1.keys()&r2.keys(); res=Counter(); examples=[]
for k in common:
 x=r1[k][0];y=r2[k][0]
 if {x,y}=={'BCR','ABL'}:
  res['cross_locus_pair']+=1
  if len(examples)<100: examples.append({'id':k,'R1':r1[k],'R2':r2[k]})
 elif 'none' not in (x,y):res['same_locus_pair']+=1
 else:res['one_or_none']+=1
print(json.dumps({'K':K,'MIN_unique_kmers_same_diagonal':MIN,'common_pairs':len(common),'pair_classes':res,'examples':examples},default=str))
