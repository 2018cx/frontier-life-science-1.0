import sys, json, collections
sys.path.insert(0,'/app/analysis')
import verify_fusion as V
R=V.Ref()
d=json.load(open("/app/analysis/paired_scan2.json"))
rows=[]
for name,dd in d.items():
    seen=set()
    for kind in ("mixed","discordant"):
        for c in dd[kind]:
            key=(c["r1"],c["r2"])
            if key in seen: continue
            seen.add(key)
            rec={"sample":name,"kind":kind,"n_pairs":dd["n_pairs"],"junction":None,"detail":""}
            for tag,seq in (("r1",c["r1"]),("r2",c["r2"])):
                r=V.resolve(seq,R)
                for k,info in r.items():
                    bp=V.exact_breakpoint(seq,R,info,k)
                    if not bp: continue
                    splits=bp if isinstance(bp[0],tuple) else [bp]
                    g1,g2=("BCR","ABL1") if k=="BCR->ABL1" else ("ABL1","BCR")
                    for sp in splits:
                        split,aend,bstart=sp[0],sp[1],sp[2]
                        mm=sp[3] if len(sp)>3 else 0
                        e1=V.exon_of(R,g1,aend-1); e2=V.exon_of(R,g2,bstart)
                        if e1[2]==0 and e2[1]==0:   # exactly at annotated splice boundaries
                            rec["junction"]=f"{g1} exon {e1[0]} -> {g2} exon {e2[0]}"
                            s=seq if info["orient"]=="fwd" else V.revcomp(seq)
                            rec["detail"]=f"{tag} split@{split} mismatches={mm}: {g1}...{s[max(0,split-25):split]}|{g2} {s[split:split+25]}..."
                            rec["canonical"]=True
            if rec["junction"] is None:
                # report any resolved junction even if not at a splice boundary
                for tag,seq in (("r1",c["r1"]),("r2",c["r2"])):
                    r=V.resolve(seq,R)
                    for k,info in r.items():
                        bp=V.exact_breakpoint(seq,R,info,k)
                        if bp:
                            splits=bp if isinstance(bp[0],tuple) else [bp]
                            g1,g2=("BCR","ABL1") if k=="BCR->ABL1" else ("ABL1","BCR")
                            split,aend,bstart=splits[0][0],splits[0][1],splits[0][2]
                            e1=V.exon_of(R,g1,aend-1); e2=V.exon_of(R,g2,bstart)
                            rec["junction"]=f"{g1} cDNA {aend-1} (exon {e1[0]}) -> {g2} cDNA {bstart} (exon {e2[0]}) [not at splice boundary]"
                            rec["canonical"]=False
            rows.append(rec)
import pandas as pd
df=pd.DataFrame(rows)
df.to_csv("/app/analysis/fusion_calls.csv",index=False)
print(df[["sample","kind","n_pairs","junction","canonical","detail"]].to_string(index=False))
print("\n=== summary per sample ===")
for name,dd in d.items():
    sub=df[df["sample"]==name]
    n_canon=sub["canonical"].sum()
    print(f"{name}: pairs={dd['n_pairs']:,} candidate_pairs={len(sub)} canonical_splice_junction_reads={n_canon} rate_per_M={1e6*len(sub)/dd['n_pairs']:.2f}")
