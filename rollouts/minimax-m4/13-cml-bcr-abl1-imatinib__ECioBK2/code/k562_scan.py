import sys, json, time
sys.path.insert(0,'/app/analysis')
import numpy as np, paired_scan2 as P
import fast_scan as FS
bcr_h,abl_h,reg,refs=FS.build()
t0=time.time(); n=0; nb=0; na=0; mixed=[]; disc=[]
for A,B in P.iter_pairs("/app/analysis/reads/K562_1.fastq.gz","/app/analysis/reads/K562_2.fastq.gz"):
    L=len(A[0]); ok=[i for i in range(len(A)) if len(A[i])==L and len(B[i])==L]
    if not ok: continue
    A=[A[i] for i in ok]; B=[B[i] for i in ok]; n+=len(A)
    mb1,ma1=P.cls(A,bcr_h,abl_h); mb2,ma2=P.cls(B,bcr_h,abl_h)
    nb+=int(((mb1>=2)&(ma1==0)).sum()+((mb2>=2)&(ma2==0)).sum())
    na+=int(((ma1>=2)&(mb1==0)).sum()+((ma2>=2)&(mb2==0)).sum())
    m=np.where(((mb1>=1)&(ma1>=1))|((mb2>=1)&(ma2>=1)))[0]
    for i in m: mixed.append({"r1":A[i],"r2":B[i],"m1":[int(mb1[i]),int(ma1[i])],"m2":[int(mb2[i]),int(ma2[i])]})
    d=np.where(((mb1>=3)&(ma1<=1)&(ma2>=3)&(mb2<=1))|((ma1>=3)&(mb1<=1)&(mb2>=3)&(ma2<=1)))[0]
    for i in d: disc.append({"r1":A[i],"r2":B[i],"m1":[int(mb1[i]),int(ma1[i])],"m2":[int(mb2[i]),int(ma2[i])]})
    if len(mixed)>4000 and len(disc)>4000: break
print(f"K562: pairs={n} BCRreads={nb} ABL1reads={na} mixed={len(mixed)} discordant={len(disc)} ({time.time()-t0:.0f}s)",flush=True)
json.dump({"n_pairs":n,"bcr_reads":nb,"abl_reads":na,"mixed":mixed[:5000],"discordant":disc[:5000]},
          open("/app/analysis/k562_scan.json","w"))
