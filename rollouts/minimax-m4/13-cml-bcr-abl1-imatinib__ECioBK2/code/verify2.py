import sys, json
sys.path.insert(0,'/app/analysis')
import verify_fusion as V
import numpy as np
R=V.Ref()
data=json.load(open("/app/analysis/paired_scan2.json"))
summary={}
for name,d in data.items():
    cands=[("mixed",x) for x in d["mixed"]]+[("discordant",x) for x in d["discordant"]]
    recs=[]
    for kind,c in cands:
        e={"kind":kind,"m1":c["m1"],"m2":c["m2"]}
        for tag,seq in (("r1",c["r1"]),("r2",c["r2"])):
            r=V.resolve(seq,R)
            if r:
                e[tag]={"chimeric":r}
                for k,v in r.items():
                    g1,k1=("BCR","bcr") if k=="BCR->ABL1" else ("ABL1","abl")
                    g2,k2=("ABL1","abl") if k=="BCR->ABL1" else ("BCR","bcr")
                    e[tag][k]={"orient":v["orient"],
                               g1+"_exon":V.exon_of(R,g1,v[k1+"_ref_pos"])[0],
                               g1+"_ref_pos":v[k1+"_ref_pos"],
                               g2+"_exon":V.exon_of(R,g2,v[k2+"_ref_pos"])[0],
                               g2+"_ref_pos":v[k2+"_ref_pos"],
                               "gap_read":v["gap_read"]}
            else:
                seeds=R.seed(seq) or R.seed(V.revcomp(seq))
                if seeds:
                    gs=sorted(set(g for _,g,_ in seeds))
                    e[tag]={"single":{g:V.exon_of(R,g,[p for _,gg,p in seeds if gg==g][0])[0] for g in gs},
                            "n_seeds":len(seeds)}
                else: e[tag]=None
        e["r1_seq"]=c["r1"]; e["r2_seq"]=c["r2"]
        recs.append(e)
    summary[name]={"n_pairs":d["n_pairs"],"n_candidates":len(recs),"records":recs}
    print("="*20,name,"pairs",d["n_pairs"],"candidates",len(recs))
    for e in recs:
        print("  kind",e["kind"],"m1",e["m1"],"m2",e["m2"])
        for tag in ("r1","r2"):
            v=e[tag]
            if v is None: print("     ",tag,"no seeds"); continue
            if "chimeric" in v:
                for k in ("BCR->ABL1","ABL1->BCR"):
                    if k in v: print("     ",tag,k,v[k])
            else: print("     ",tag,"single",v["single"],"n_seeds",v["n_seeds"])
json.dump(summary,open("/app/analysis/fusion_verified2.json","w"),indent=1)
