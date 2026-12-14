import gemmi, gzip, json, numpy as np
PATH='/app/analysis/pdb/{}.cif.gz'
def load(pdb):
    s=gemmi.read_structure(PATH.format(pdb))
    doc=gemmi.cif.read_string(gzip.open(PATH.format(pdb),'rt').read())
    names={}
    t=doc[0].find(['_chem_comp.id','_chem_comp.name','_chem_comp.formula'])
    for row in t: names[row[0]]=(row[1],row[2])
    return s,names
def find_mos(s):
    out=[]
    for chain in s[0]:
        for res in chain:
            for a in res:
                if a.element==gemmi.Element('Mo'): out.append((chain.name,res.name,a))
    return out
def v(a): return np.array([a.pos.x,a.pos.y,a.pos.z])
def instances(pdb, tgt):
    s,names=load(pdb); mos=find_mos(s); res=[]
    for chain in s[0]:
        for r in chain:
            if r.het_flag=='H' and r.name==tgt:
                atoms=list(r)
                best=min(((float(np.linalg.norm(v(a)-v(mo))),a,mo,mc,mn) for a in atoms for (mc,mn,mo) in mos), key=lambda x:x[0])
                contacts={}
                for c2 in s[0]:
                    for r2 in c2:
                        if r2.het_flag=='A':
                            md=min(float(np.linalg.norm(v(a2)-v(a))) for a2 in r2 for a in atoms)
                            if md<=4.0: contacts[(r2.name,c2.name,r2.seqid.num)]=md
                res.append(dict(pdb=pdb,chain=chain.name,ccd=tgt,name=names[tgt][0],
                    occ=float(np.mean([a.occ for a in atoms])),
                    mo_chain=best[3],mo_res=best[4],mo_dist=best[0],mo_atom=(best[1].name,best[1].element.name),
                    atoms=[(a.name,a.element.name,v(a).tolist()) for a in atoms],
                    contacts=sorted([(k[0],k[1],k[2],round(d,2)) for k,d in contacts.items()], key=lambda x:x[3])))
    return s,res
allres={}
for pdb,tgt in [('3BDJ','141'),('8J79','141'),('1JRP','141'),('3EUB','XAN')]:
    s,rs=instances(pdb,tgt); allres[pdb]=rs
    print(f"\n== {pdb} {tgt} {rs[0]['name']}  ({len(rs)} binding-site copies)")
    for r in rs:
        print(f" chain {r['chain']} occ={r['occ']:.2f} nearest Mo ({r['mo_chain']}/{r['mo_res']}) via {r['mo_atom'][0]}({r['mo_atom'][1]}): {r['mo_dist']:.2f} A")
        print("   contacts:", [(c[0],c[2],c[3]) for c in r['contacts'][:8]])
json.dump(allres, open('/app/analysis/pdb/geometry.json','w'), indent=1)

# Mo-centered Kabsch RMSD: align on element-labeled heavy atoms, origin at Mo
def kabsch(P,Q):
    Pc=P-P.mean(0); Qc=Q-Q.mean(0)
    H=Pc.T@Qc; U,S,Vt=np.linalg.svd(H); d=np.sign(np.linalg.det(Vt.T@U.T))
    D=np.diag([1,1,d]); R=Vt.T@D@U.T
    return np.sqrt(np.mean(np.sum((Pc@R.T-Qc)**2,1)))
def elem_cloud(r):
    mo=[a for c in [allres[r['pdb']]] for x in c for a in x['atoms'] if a[0]==r['mo_atom'][0]]
    return np.array([a[2] for a in r['atoms']])
def mo_pos(r):
    s,_=load(r['pdb'])
    for ch in s[0]:
        for rr in ch:
            for a in rr:
                if a.element==gemmi.Element('Mo') and ch.name==r['mo_chain'] and rr.name==r['mo_res']:
                    return v(a)
def centered(pdb,idx):
    r=allres[pdb][idx]; c=np.array([a[2] for a in r['atoms']])-mo_pos(r)
    elems=[a[1] for a in r['atoms']]
    return c,elems
print("\nMo-centered ligand pose RMSDs (heavy atoms, element-labeled nearest-neighbor assignment):")
pairs=[('3BDJ',0,'8J79',0),('3BDJ',0,'1JRP',0),('3BDJ',0,'3EUB',0),('8J79',0,'3EUB',0),('1JRP',0,'3EUB',0)]
for a,ia,b,ib in pairs:
    Pa,ea=centered(a,ia); Pb,eb=centered(b,ib)
    # nearest-neighbor matching by element then position
    used=set(); pairs_matched=[]
    for i,(p,e) in enumerate(zip(Pa,ea)):
        cand=[(np.linalg.norm(p-q),j) for j,(q,e2) in enumerate(zip(Pb,eb)) if e2==e and j not in used]
        if cand:
            d,j=min(cand); used.add(j); pairs_matched.append((p,Pb[j]))
    P=np.array([x[0] for x in pairs_matched]); Q=np.array([x[1] for x in pairs_matched])
    print(f" {a} vs {b}: RMSD={kabsch(P,Q):.2f} A over {len(P)} matched atoms")
