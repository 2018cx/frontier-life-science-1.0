import pysam, random, time, sys
url="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90671001-GCST90672000/GCST90671940/harmonised/GCST90671940.h.tsv.gz"
out=open("/app/analysis/results/ukb_empirical_null.txt","w", buffering=1)
def log(s):
    out.write(s+"\n"); out.flush(); print(s, flush=True)
tb=pysam.TabixFile(url, index=url+".tbi")
chrlen={"1":248956422,"2":242193529,"3":198295559,"4":190214555,"5":181538259,"6":170805979,"7":159345973,"8":145138636,"9":138394717,"10":133797422,"11":135086622,"12":133275309,"13":114364328,"14":107043718,"15":101991189,"16":90338345,"17":83257441,"18":80373285,"19":58617616,"20":64444167,"21":46709983,"22":50818468}
def minp(c,a,b):
    best=1.0; n=0; lead=None
    for rec in tb.fetch(str(c), int(a), int(b)):
        p=rec.split("\t")
        try:
            pv=float(p[7]); pos=int(float(p[1]))
        except Exception:
            continue
        n+=1
        if pv<best:
            best=pv
            lead=(pos,p[8],p[3],p[2],pv)
    return best,n,lead
random.seed(17)
wins=[]
while len(wins)<40:
    c=random.choice(list(chrlen))
    L=chrlen[c]
    a=random.randint(3_000_000, L-3_000_000-250000)
    wins.append((c,a,a+250000))
obs=[]
t0=time.time()
for i,(c,a,b) in enumerate(wins,1):
    mp,n,lead=minp(c,a,b)
    if n>=30:
        obs.append(mp)
    if i%5==0:
        log(f"# progress {i} usable {len(obs)} elapsed {time.time()-t0:.1f} last {c}:{a} n={n} minp={mp:.3e}")
obs.sort()
log(f"usable {len(obs)}")
loci={
 "CALCA_CALCB": ("11", 14904997-50000, 15083701+50000),
 "CALCRL": ("2", 187341946-50000, 187448506+50000),
 "RAMP1": ("2", 237858893-50000, 237923438+50000),
 "CALCR": ("7", 93424486-50000, 93575738+50000),
 "RAMP2": ("17", 42758447-50000, 42763537+50000),
 "RAMP3": ("7", 45157648-50000, 45208133+50000),
 "INS": ("11", 2159779-50000, 2161221+50000),
 "ACTB": ("7", 5526409-50000, 5563902+50000),
}
for name,(c,a,b) in loci.items():
    mp,n,lead=minp(c,max(1,a),b)
    k=sum(1 for r in obs if r <= mp)
    emp=(k+1)/(len(obs)+1) if obs else float("nan")
    log(f"{name} span={b-a} n={n} minp={mp:.6e} emp={emp:.4f} k={k}/{len(obs)} lead={lead}")
log(f"n_lt_5e-8 {sum(p<5e-8 for p in obs)}")
log(f"n_lt_1e-5 {sum(p<1e-5 for p in obs)}")
log(f"n_lt_1e-4 {sum(p<1e-4 for p in obs)}")
if obs:
    log(f"best_random {obs[0]:.6e} median {obs[len(obs)//2]:.6e}")
log(f"ELAPSED {time.time()-t0:.1f}")
