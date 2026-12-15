import json
from Bio.Align import PairwiseAligner
H=json.load(open("homologs.json"))
def s1(g):
    r=[d for d in H[g]["domains"] if d[2]=="Peptidase S1"][0]
    return H[g]["seq"][r[0]-1:r[1]]
klk=H["KLKB1"]["seq"]; klk_dom=s1("KLKB1")
epitope=[410,412,414,415,416,418,419,434,435,437,438,439,475,477,478,479,480,483,
         527,528,554,555,572,573,574,575,578,597,598,599,600,601,602,603,604,609,611]
active=[434,483,572,578]
hotspot=sorted(set([434,437,478,479,483,527,572,573,575,597,599,600,601,604]))
def aligner():
    a=PairwiseAligner(); a.mode="global"; a.match_score=2; a.mismatch_score=-1
    a.open_gap_score=-3; a.extend_gap_score=-1; return a
def map_q2s(query,subject):
    a=aligner().align(query,subject)[0]; m={}
    for (qs,qe),(ss,se) in zip(*a.aligned):
        for q,s in zip(range(qs,qe),range(ss,se)): m[q]=s
    return m
rows=[]
for g in H:
    if g=="KLKB1": continue
    dom=s1(g); q2s=map_q2s(klk_dom,dom)
    ident=sum(klk_dom[q]==dom[s] for q,s in q2s.items()); tot=len(q2s)
    def subset(positions):
        ok=n=0; det=[]
        for up in positions:
            qi=up-391
            if qi in q2s:
                n+=1; m=klk_dom[qi]==dom[q2s[qi]]; ok+=m
                det.append([up,klk_dom[qi],dom[q2s[qi]],m])
        return ok,n,det
    eo,en,ed=subset(epitope); ao,an,_=subset(active); ho,hn,_=subset(hotspot)
    rows.append({"gene":g,"acc":H[g]["acc"],"name":H[g]["name"],"domain_len":len(dom),
                 "domain_identity_pct":round(100*ident/tot,1),
                 "epitope_identity_pct":round(100*eo/en,1) if en else None,"epitope_aligned":en,
                 "active_center_pct":round(100*ao/an,1) if an else None,
                 "hotspot_pct":round(100*ho/hn,1) if hn else None,"epitope_detail":ed})
rows.sort(key=lambda r:-r["domain_identity_pct"])
print(f"{'gene':7} {'acc':8} {'domLen':6} {'dom%':6} {'epitope%(n)':13} {'active4%':9} {'hotspot%':9} name")
for r in rows:
    ep=f"{r['epitope_identity_pct']:.1f} ({r['epitope_aligned']})" if r['epitope_identity_pct'] is not None else "n/a"
    ac=f"{r['active_center_pct']:.1f}" if r['active_center_pct'] is not None else "n/a"
    hs=f"{r['hotspot_pct']:.1f}" if r['hotspot_pct'] is not None else "n/a"
    print(f"{r['gene']:7} {r['acc']:8} {r['domain_len']:6d} {r['domain_identity_pct']:6.1f} {ep:>13} {ac:>9} {hs:>9}  {r['name'][:34]}")
json.dump(rows,open("selectivity_seq.json","w"),indent=1)
print("\nResidue-by-residue epitope (uppercase=identical, lowercase=different, -=gap):")
print("KLKB1  ","".join(klk[p-1] for p in epitope))
for g in ["F11","F12","PLG","PLAT","F2","F10","KLK1","PRSS1","ELANE"]:
    dom=s1(g); q2s=map_q2s(klk_dom,dom); line=[]
    for up in epitope:
        qi=up-391
        if qi in q2s:
            aa=dom[q2s[qi]]; line.append(aa if aa==klk[up-1] else aa.lower())
        else: line.append("-")
    print(g.ljust(7),"".join(line))
