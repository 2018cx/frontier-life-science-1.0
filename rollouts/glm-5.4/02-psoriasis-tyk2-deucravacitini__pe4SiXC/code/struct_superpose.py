"""Superpose every JAK1/JAK2/JAK3 PDB chain that covers the JH2 domain onto TYK2 JH2 (6NZP chain A),
and report what sits at the positions of the deucravacitinib pocket residues."""
import gemmi, json, numpy as np, os, re
from Bio import Align
R='/app/data/raw/pdb'
ref=gemmi.read_structure(R+'/6NZP.cif.gz'); refA=ref[0]['A']
ref_res=[r for r in refA if gemmi.find_tabulated_residue(r.name) is not None and gemmi.find_tabulated_residue(r.name).is_amino_acid()]
ref_seq=''.join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in ref_res)
ref_first=ref_res[0].seqid.num
uni={k:json.load(open('/app/data/raw/uniprot_%s.json'%k)) for k in ['P29597','P23458','O60674','P52333']}
useq={k:uni[k]['sequence']['value'] for k in uni}
jh2={'P29597':(589,875),'P23458':(583,855),'O60674':(545,809),'P52333':(521,781)}
name={'P23458':'JAK1','O60674':'JAK2','P52333':'JAK3'}
pocket=json.load(open('/app/analysis/tables/pocket_residues_jak_family.json'))['pocket']
al=Align.PairwiseAligner(); al.open_gap_score=-11; al.extend_gap_score=-1
ref_ca={r.seqid.num:np.array([r['CA'][0].pos.x,r['CA'][0].pos.y,r['CA'][0].pos.z]) for r in ref_res if r['CA']}
ent=json.load(open(R+'/jak_entries.json'))
refup=useq['P29597']
def kabsch(P,Q):
    Pc=P-P.mean(0); Qc=Q-Q.mean(0); H=Pc.T@Qc; U,S,Vt=np.linalg.svd(H); d=np.sign(np.linalg.det(Vt.T@U.T)); D=np.diag([1,1,d]); Rm=Vt.T@D@U.T; return Rm
results=[]
for jn,ids in ent.items():
    acc={'JAK1':'P23458','JAK2':'O60674','JAK3':'P52333'}[jn]
    for e in ids:
        try: st=gemmi.read_structure('%s/%s.cif.gz'%(R,e))
        except Exception as ex: print('skip',e,ex); continue
        for ch in st[0]:
            res=[r for r in ch if gemmi.find_tabulated_residue(r.name) is not None and gemmi.find_tabulated_residue(r.name).is_amino_acid()]
            if len(res)<200: continue
            seq=''.join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in res)
            a=max(al.align(seq,useq[acc]),key=lambda x:x.score)
            cov=[(int(a.aligned[0][i][0]),int(a.aligned[0][i][1]),int(a.aligned[1][i][0]),int(a.aligned[1][i][1])) for i in range(len(a.aligned[0]))]
            u0=min(c[2] for c in cov)+1; u1=max(c[3] for c in cov)
            s,t=jh2[acc]
            if (min(u1,t)-max(u0,s))/(t-s)<0.7: continue   # must cover >=70% of JH2
            # uniprot position -> structure residue
            upos={}
            for (xs,xe,ys,ye) in cov:
                for i,j in zip(range(xs,xe),range(ys,ye)): upos[ys+1+(j-ys)]=res[xs+(i-xs)]
            # map TYK2 pocket positions through JH2 alignment (TYK2 uni pos -> JAK uni pos)
            ja=max(al.align(useq['P29597'][jh2['P29597'][0]-1:jh2['P29597'][1]],useq[acc][s-1:t]),key=lambda x:x.score)
            t2j={}
            for (xs,xe),(ys,ye) in zip(ja.aligned[0],ja.aligned[1]):
                for i,j in zip(range(xs,xe),range(ys,ye)): t2j[jh2['P29597'][0]+i]=s+j
            # superpose on shared CA of JH2
            P=[];Q=[]
            for tp in range(jh2['P29597'][0],jh2['P29597'][1]+1):
                if tp in t2j and t2j[tp] in upos and tp in ref_ca and upos[t2j[tp]]['CA']:
                    Q.append(ref_ca[tp]); P.append(np.array([upos[t2j[tp]]['CA'][0].pos.x,upos[t2j[tp]]['CA'][0].pos.y,upos[t2j[tp]]['CA'][0].pos.z]))
            P=np.array(P);Q=np.array(Q)
            if len(P)<100: continue
            Rm=kabsch(P,Q); P2=(P-P.mean(0))@Rm.T+Q.mean(0); rmsd=np.sqrt(((P2-Q)**2).sum(1).mean())
            resrow=[(p, t2j.get(p), (upos[t2j[p]].name if (p in t2j and t2j[p] in upos) else '-')) for p in pocket]
            missing=[p for p,j,rn in resrow if rn=='-']
            results.append(dict(jak=name[acc],pdb=e,chain=ch.name,uniprot_range=(u0,u1),n_ca=len(P),rmsd=round(float(rmsd),2),pocket=[(p,rn) for p,j,rn in resrow],missing=missing,method=st.meta))
            print('%s %s %s uni %d-%d  nCA=%d  RMSD=%.2f A  pocket missing=%s'%(name[acc],e,ch.name,u0,u1,len(P),rmsd,missing))
            print('     pocket:', ' '.join('%d%s'%(rn and p,rn) for p,j,rn in resrow))
json.dump(results,open('/app/analysis/tables/jak_jh2_superposition.json','w'),indent=1)
print('n chains:',len(results))
