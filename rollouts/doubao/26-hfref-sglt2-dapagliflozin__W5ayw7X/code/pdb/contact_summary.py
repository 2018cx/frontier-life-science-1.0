import json
from collections import OrderedDict
out=json.load(open("contacts.json"))
names={"8HEZ":"dapagliflozin","8HDH":"canagliflozin","7VSI":"empagliflozin","8HG7":"sotagliflozin","8HIN":"phlorizin"}
per={}
for o in out:
    d=OrderedDict()
    for n,aa,dist,tm in sorted(o["contacts_4.0"], key=lambda x:x[2]):
        if n not in d: d[n]=(aa,dist,tm)
    per[o["pdb"]]=d
    tight=[(n,)+v for n,v in d.items() if v[1]<=3.5]
    print("="*80)
    print(o["pdb"], names[o["pdb"]], "| unique residues <=4.0A:", len(d), "| <=3.5A:", len(tight),
          "| Na centroid dist:", o["Na_centroid_dist"])
    print("  tight (<=3.5 A):", ", ".join(f"{aa}{n}({tm},{dist})" for n,aa,dist,tm in tight))
    print("  all <=4.0 A:", ", ".join(f"{aa}{n}" for n,(aa,dist,tm) in d.items()))
# consensus: residues contacted in all 5 vs >=4
sets={k:set(v) for k,v in per.items()}
allres=set().union(*sets.values())
print("="*80)
print("consensus contact residues (of %d union residues):" % len(allres))
for n in sorted(allres):
    hits=[k for k in per if n in per[k]]
    aa=next(per[k][n][0] for k in hits)
    tm=next(per[k][n][2] for k in hits)
    if len(hits)>=4: print(f"  {aa}{n:<4d} {tm:9s} in {len(hits)}/5: {','.join(hits)}")
json.dump({k:[{"res":n,"aa":v[0],"dist":v[1],"tm":v[2]} for n,v in d.items()] for k,d in per.items()},
          open("contacts_clean.json","w"), indent=1)
