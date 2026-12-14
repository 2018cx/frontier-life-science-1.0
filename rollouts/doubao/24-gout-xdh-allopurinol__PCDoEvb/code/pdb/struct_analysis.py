import gemmi, gzip, json, numpy as np

PATH='/app/analysis/pdb/{}.cif.gz'
def load(pdb):
    s=gemmi.read_structure(PATH.format(pdb))
    doc=gemmi.cif.read_string(gzip.open(PATH.format(pdb),'rt').read())
    block=doc[0]
    names={}
    try:
        t=block.find(['_chem_comp.id','_chem_comp.name','_chem_comp.formula'])
        for row in t: names[row[0]]=(row[1],row[2])
    except Exception:
        pass
    return s,names

def find_mos(s):
    mos=[]
    for chain in s[0]:
        for res in chain:
            for atom in res:
                if atom.element==gemmi.Element('Mo'):
                    mos.append((chain.name,res.seqid.num,res.name,atom))
    return mos

def v(a): return np.array([a.pos.x,a.pos.y,a.pos.z])

def analyze(pdb, targets):
    s,cn=load(pdb)
    mos=find_mos(s)
    print(f"\n===== {pdb}  resolution={s.resolution:.2f} A  Mo atoms={len(mos)}")
    seen=set()
    for chain in s[0]:
        for res in chain:
            if res.het_flag=='H' and res.name not in seen:
                seen.add(res.name)
    print("non-polymer components:", {c:cn.get(c,('?','?'))[0] for c in sorted(seen)})
    model=s[0]
    found=[]
    for tgt in targets:
        for chain in model:
            for res in chain:
                if res.het_flag=='H' and res.name==tgt:
                    atoms=list(res)
                    occ=float(np.mean([a.occ for a in atoms]))
                    best=None
                    for (mc,ms,mr,moat) in mos:
                        for a in atoms:
                            d=float(np.linalg.norm(v(a)-v(moat)))
                            if best is None or d<best[0]: best=(d,a.name,a.element.name,moat,mc,mr)
                    d,an,el,moat,mc,mr=best
                    print(f"  TARGET {tgt} ({cn.get(tgt,('?',''))[0]}) chain {chain.name}: n_atoms={len(atoms)} occ={occ:.2f} | nearest Mo in {mc}/{mr}: atom {an}({el}) d={d:.2f} A")
                    contacts={}
                    for c2 in model:
                        for r2 in c2:
                            if r2.het_flag=='A':
                                mind=9e9
                                for a2 in r2:
                                    for a in atoms:
                                        mind=min(mind,float(np.linalg.norm(v(a2)-v(a))))
                                if mind<=4.0: contacts[(c2.name,r2.seqid.num,r2.name)]=mind
                    for k,dd in sorted(contacts.items(),key=lambda kv:kv[1])[:10]:
                        print(f"      contact {k[2]:3s} {k[0]}/{k[1]:4d} {dd:.2f} A")
                    # all Mo distances
                    md=sorted((round(float(np.linalg.norm(v(a)-v(moat))),2),a.name,a.element.name) for a in atoms)[:4]
                    print("      closest ligand atoms to Mo:", md)
                    found.append((tgt,chain.name,res,atoms,moat,d,contacts,occ))
    return s,found

structures={'3BDJ':None,'8J79':None,'1JRP':None,'3EUB':None,'1JRO':None}
allfound={}
for pdb in structures:
    s,found=analyze(pdb, ['OXY','ALX','ALO','ALL','XAN','HXAN'])
    allfound[pdb]=[f[0] for f in found]
json.dump(allfound, open('/app/analysis/pdb/targets_found.json','w'), indent=1)
