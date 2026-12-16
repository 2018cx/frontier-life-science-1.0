import numpy as np,csv,json
from Bio.PDB import PDBParser,Superimposer
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner,substitution_matrices
from scipy.spatial import cKDTree
from get import genes
al=PairwiseAligner(substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-.5)
def align(a,b):return {int(i):int(j) for i,j in al.align(a,b)[0].indices.T if min(i,j)>=0}
def load(k):return PDBParser(QUIET=True).get_structure(k,k)[0]
def res(c):return [r for r in c if r.id[0]==' ' and 'CA' in r]
def seq(rs):return ''.join(seq1(r.resname) for r in rs)
def atoms(rs):return [a for r in rs for a in r if a.element!='H']
def xyz(ats):return np.array([a.coord for a in ats])
def lab(r):return r.parent.id+seq1(r.resname)+str(r.id[1])+r.id[2].strip()
def sr(k,c):return ''.join(seq1(''.join(l[19:].split())) for l in open(k) if l.startswith('SEQRES') and l[11]==c)
ref={k:json.load(open(k))['sequence']['value'] for k in genes};s=ref['KLKB1'][390:631];vh,vl=next(row[6:8] for row in csv.reader(open('thera')) if row[0]=='Lanadelumab');print('VH VL',len(vh),len(vl))
sets=[];out=open('pairs.tsv','w');print('pdb antigen fab min_A atoms',file=out)
for k,abc in [('4OGY','AHL'),('4OGY','BMN'),('4OGX','AHL')]:
 m=load(k);a,h,l=abc;ag=atoms(res(m[a]));fab=atoms(res(m[h])+res(m[l]));print(k,abc,'SEQRES',[(len(v),sr(k,c).startswith(v)) for c,v in zip(abc,[s,vh,vl])],[(i+391,x,y) for i,(x,y) in enumerate(zip(s,sr(k,a))) if x!=y]);pairs={}
 for i,js in enumerate(cKDTree(xyz(ag)).query_ball_tree(cKDTree(xyz(fab)),5)):
  for j in js:
   u,v=ag[i],fab[j];key=u.parent,v.parent;pairs[key]=min(pairs.get(key,(99,'')),(float(u-v),u.name+'-'+v.name))
 for (u,v),(d,n) in pairs.items():print(k,lab(u),lab(v),round(d,3),n,file=out)
 for cutoff in [3.5,4,4.5]:
  p=[(u,v) for (u,v),(d,n) in pairs.items() if d<=cutoff];ep={u.id[1] for u,v in p};pa={lab(v).replace('M','H',1) if v.parent.id=='M' else ('L'+lab(v)[1:] if v.parent.id=='N' else lab(v)) for u,v in p};print(cutoff,len(p),len(ep),len(pa));
  if cutoff==4:sets.append((ep,pa));print('ep',*(s[i-391]+str(i) for i in sorted(ep)),'par',*sorted(pa))
 if k=='4OGY' and a=='A':
  target=m;F=fab
  for i in [434,483,578,572]:
   print(i,sorted((round(float(u-v),2),u.name,lab(v.parent),v.name) for u in m[a][i] for v in fab)[:4])
ep=sets[0][0];print('common',sorted(set.intersection(*(e for e,p in sets))),sorted(set.intersection(*(p for e,p in sets))))
for g,b in ref.items():
 if g in ['KNG1','SERPING1']:continue
 z=align(s,b);print(g,len(z),sum(s[i]==b[j] for i,j in z.items()),sum(i-391 in z and s[i-391]==b[z[i-391]] for i in ep),''.join(b[z[i-391]] if i-391 in z else '-' for i in sorted(ep)),''.join(b[z[i-391]] if i-391 in z else '-' for i in [434,483,578,572]))
for k,c,g in [('5F8T','A','KLKB1'),('2ANW','A','KLKB1'),('1ZOM','A','F11'),('1PPB','H','F2'),('1DAN','H','F7'),('2P16','A','F10'),('5TJX','A','KLKB1'),('6B77','B','F12'),('4ZAE','A','F9'),('1SPJ','A','KLK1')]:
 import os
 if not os.path.exists(k):continue
 m=load(k);rs=res(m[c]);b=seq(rs);z=align(s,b);q=align(b,ref[g]);matches=sum(b[i]==ref[g][j] for i,j in q.items());print(k,g,len(b),matches)
 if matches<.85*len(b):continue
 pairs=[(target['A'][i+391]['CA'],rs[j]['CA']) for i,j in z.items() if i+391 in target["A"]];sup=Superimposer()
 for _ in range(4):
  sup.set_atoms(*zip(*pairs));r,t=sup.rotran;pairs=[(u,v) for u,v in pairs if np.linalg.norm(u.coord-v.coord@r-t)<2.5]
 sup.apply(list(m.get_atoms()));tree=cKDTree(xyz(F));print('core',len(pairs),round(sup.rms,3))
 for rr in [rs]+([res(m['P'])] if k=='5F8T' else []):
  aa=atoms(rr);d,j=tree.query(xyz(aa));print('overlap <2A',sum(d<2),sorted(set(lab(u.parent) for u,x in zip(aa,d) if x<2)),sorted(set(lab(F[i].parent) for i,x in zip(j,d) if x<2)))
  if rr!=rs:print('peptide',seq(rr),[(lab(u),round(min(tree.query(xyz(atoms([u])))[0]),2)) for u in rr])
