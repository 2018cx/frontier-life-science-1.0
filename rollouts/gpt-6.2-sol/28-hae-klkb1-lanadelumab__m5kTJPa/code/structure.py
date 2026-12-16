import csv,json,re,copy
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB import MMCIFParser, ShrakeRupley
from Bio.Align import PairwiseAligner,substitution_matrices
from Bio.SeqUtils import seq1
from pathlib import Path
P=Path('analysis/raw'); T=Path('analysis/tables'); T.mkdir(exist_ok=True)
S={a:json.loads((P/(a+'.json')).read_text())['sequence']['value'] for a in ['P03952','P03951','P00748','P00747','P00742','P00734','P06870']}; wt=S['P03952']

def cif(p):return MMCIF2Dict(str(P/(p+'.cif')))
def atoms(d,chain,group='ATOM',resname=None):
 tags='group_PDB auth_asym_id label_seq_id auth_seq_id label_comp_id label_atom_id type_symbol label_alt_id Cartn_x Cartn_y Cartn_z'.split(); out=[]
 for g,c,n,au,aa,at,el,alt,x,y,z in zip(*(d['_atom_site.'+k] for k in tags)):
  if g==group and c==chain and el not in ('D','H') and alt in ('.','A') and (resname is None or aa==resname):out.append((int(n) if n.isdigit() else au,aa,at,el,(float(x),float(y),float(z))))
 return out

def xyz(a):return np.array([v[-1] for v in a]);
def offset(a,k): return [(v[0]+k,*v[1:]) for v in a]
def to_res(a):return {v[0]:v[1] for v in a}
def label(a):return f'{seq1(a[1])}{a[0]}:{a[2]}'

def area(p,ac,hc,lc):
 st=MMCIFParser(QUIET=True,auth_residues=False).get_structure(p,str(P/(p+'.cif')))[0]
 for c in list(st):
  if c.id not in (ac,hc,lc): st.detach_child(c.id);continue
  for r in list(c):
   if r.id[0]!=' ':c.detach_child(r.id)
 sr=ShrakeRupley(n_points=480)
 sr.compute(st,level='R'); complex_area={(r.parent.id,r.id):r.sasa for r in st.get_residues()}
 losses={}; res={}
 for ids in (ac,hc+lc):
  sub=copy.deepcopy(st)
  for c in list(sub):
   if c.id not in ids:sub.detach_child(c.id)
  sr.compute(sub,level='R')
  for r in sub.get_residues():res[r.parent.id,r.id[1]+(390 if r.parent.id==ac else 0)]=r.sasa-complex_area[r.parent.id,r.id]
  losses[ids]=sum(r.sasa-complex_area[r.parent.id,r.id] for r in sub.get_residues())
 return losses,res

gs=json.loads((P/'lanadelumab.json').read_text())['content'][0]['protein']['subunits']; H,L=[x['sequence'] for x in (gs[0],gs[2])];
refs=[]
for p,ac,hc,lc in [('4OGX','A','H','L'),('4OGY','A','H','L'),('4OGY','B','M','N')]:
 d=cif(p); cseq=[''.join(x.split()) for x in d['_entity_poly.pdbx_seq_one_letter_code_can']]; print(p,ac,d['_exptl.method'],d['_refine.ls_d_res_high'],'Fab heavy/light lengths/exact prefix',[(len(v), u.startswith(v)) for u,v in zip((H,L),cseq[1:])], 'engineered sequence differences',[(i,wt[i-1],s) for i,s in enumerate(cseq[0],391) if wt[i-1]!=s]);
 a=offset(atoms(d,ac),390); chains={c:atoms(d,c) for c in (hc,lc)}; b=chains[hc]+chains[lc]; D=cdist(xyz(a),xyz(b))
 loss,per=area(p,ac,hc,lc); print('burial individual sides (A²)',{k:round(v,1) for k,v in loss.items()}); ep=set(); weighted={}
 for cutoff in (3.5,4.0,4.5,5.0):
  print('cutoff',cutoff,'epitope',len({a[i][0] for i in np.where(D.min(axis=1)<=cutoff)[0]}),'paratope H,L',*[len({b[i][0] for i in range(m,n) if D[:,i].min()<=cutoff}) for m,n in [(0,len(chains[hc])),(len(chains[hc]),len(b))]])
 with (T/f'interface_{p}_{ac}.tsv').open('w') as f:
  w=csv.writer(f,delimiter='\t');w.writerow(['KLKB1 atom','Fab chain','Fab atom','distance_A','KLKB1 side residue burial_A2','Fab side residue burial_A2']);
  for i,j in np.argwhere(D<=4.0):
   c=hc if j<len(chains[hc]) else lc;w.writerow([label(a[i]),c,label(b[j]),round(D[i,j],3),round(per[ac,a[i][0]],2),round(per[c,b[j][0]],2)]); ep.add(a[i][0]); weighted[a[i][0]]=per[ac,a[i][0]]
 print('epitope',[(to_res(a)[i],i,round(weighted[i],1)) for i in sorted(ep)])
 for c,aa in chains.items():
  dd=cdist(xyz(aa),xyz(a)).min(axis=1); par=sorted({aa[i][0] for i in np.where(dd<=4)[0]}); print('paratope',c,[(seq1(to_res(aa)[i])+str(i),round(per[c,i],1)) for i in par])
 for aa,at in [(434,'NE2'),(483,'OD1'),(578,'OG'),(572,'OD1'),(576,'N')]:
  isel=[i for i,v in enumerate(a) if v[0]==aa and v[2]==at];
  for i in isel:
   j=D[i].argmin(); print('pocket',label(a[i]), hc if j<len(chains[hc]) else lc,label(b[j]),round(D[i,j],2))
 pol=[(D[i,j],label(a[i]),hc if j<len(chains[hc]) else lc,label(b[j])) for i,j in np.argwhere(D<=3.5) if (a[i][3],b[j][3]) in [('N','O'),('O','N')]]; print('N-O candidate contacts',[(round(x,2),y,c,z) for x,y,c,z in sorted(pol)])
 refs.append((a,b,ep,weighted))
print('pairwise epitope Jaccard',*[round(len(x[2]&y[2])/len(x[2]|y[2]),3) for i,x in enumerate(refs) for y in refs[i+1:]])

a,b,ep,weighted=refs[0];
def align(q,s):
 al=PairwiseAligner();al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-11;al.extend_gap_score=-1; return al.align(q,s)[0]
def resmap(al,q0,s0):return {i+q0:j+s0 for (l,r),(u,v) in zip(*al.aligned) for i,j in zip(range(l,r),range(u,v))}

def ca(ats):return {v[0]:v[-1] for v in ats if v[2]=='CA'}
def fit(a,m,mapping):
 q=ca(a); s=ca(m); common=[(i,j) for i,j in mapping.items() if i in q and j in s]; A=np.array([q[i] for i,j in common]); B=np.array([s[j] for i,j in common]);
 keep=np.ones(len(A),bool)
 for _ in range(6):
  ac=A[keep].mean(axis=0);bc=B[keep].mean(axis=0);u,_,vt=np.linalg.svd((B[keep]-bc).T@(A[keep]-ac));sgn=np.linalg.det(u@vt); R=u@np.diag([1,1,sgn])@vt
  tx=lambda x:(x-bc)@R+ac
  dev=np.linalg.norm(A-tx(B),axis=1); new=dev<=2.0
  if np.array_equal(new,keep): break
  if sum(new)<30: break
  keep=new
 return tx,(len(A),int(sum(keep)),round(np.sqrt(np.mean(dev[keep]**2)),2),round(np.sqrt(np.mean(dev**2)),2))
for gene,ac,start,p,c,lig in [
 ('KLKB1','P03952',391,'2ANY','A',('HETATM','A','BEN')),('KLKB1','P03952',391,'5TJX','A',('HETATM','A','GBT')),('KLKB1','P03952',391,'6O1G','A',('HETATM','A','7SD')),('Pre-KLKB1','P03952',391,'6I44','A',None),('FXIa','P03951',388,'4CRG','A',None),('FXIIa','P00748',373,'6X0S','A',None),('FXa','P00742',235,'1NFX','A',None),('Thrombin','P00734',364,'1PPB','H',('HETATM','H','0G6')),('Plasmin','P00747',581,'6D3Y','A',('ATOM','C',None)),('KLK1','P06870',25,'1SPJ','A',None)]:
 d=cif(p); inds=[i for i,s in enumerate(d['_struct_ref_seq.pdbx_strand_id']) if c in s.split(',') and d['_struct_ref_seq.pdbx_db_accession'][i]==ac]; ind=inds[0]; off=int(d['_struct_ref_seq.db_align_beg'][ind])-int(d['_struct_ref_seq.seq_align_beg'][ind]); m=offset(atoms(d,c),off); mcat=[v for v in m if v[0]>=start];
 al=align(wt[390:],S[ac][start-1:]); mapping=resmap(al,391,start); tx,stats=fit(a,mcat,mapping); E=cdist(tx(xyz(m)),xyz(b)); covered=[i for i in sorted(ep) if mapping.get(i) in ca(mcat)]; matches=[i for i in covered if wt[i-1]==S[ac][mapping[i]-1]]; clash=sorted({m[i][0] for i in np.where(E.min(axis=1)<2)[0]});
 print('superposition',gene,p,'total/core CA RMSDcore/RMSDall',stats,'epitope identity',len(matches),len(covered),'burial-weighted identity',round(sum(weighted[i] for i in matches)/sum(weighted[i] for i in covered),3),'clash residues <2A',len(clash),clash,'clash pairs',int((E<2).sum())); print('differences',[(wt[i-1]+str(i), S[ac][mapping[i]-1]+str(mapping[i])) for i in covered if i not in matches]); print('alignment triad',[(i,mapping.get(i), S[ac][mapping[i]-1] if i in mapping else '-') for i in (434,483,578)])
 tri=[v for v in m if v[0] in {mapping.get(434),mapping.get(483),mapping.get(578)}]; print('mapped catalytic residues observed',[f'{k}:{aa}' for k,aa in sorted(to_res(tri).items())]);
 if p in ('6I44','6O1G'): print('upstream clash residues', [i for i in clash if i<391]);
 if lig:
  g,ch,r=lig; l=atoms(d,ch,g,r); X=cdist(tx(xyz(l)),xyz(b));
  ids=np.argwhere(X<2); print('ligand overlay',p,r,'lig atoms',len(l),'atoms within 2A Fab',len(set(ids[:,0])), 'min A',round(X.min(),2)); print('clashes',[(label(l[i]),label(b[j]),round(X[i,j],2)) for i,j in sorted(ids,key=lambda ij:X[tuple(ij)])[:8]])
# Positive control for another target: independently sequence-verify an anti-FXIIa Fab.
d=cif('8R8D'); fda=next(x for x in json.loads((P/'garadacimab.json').read_text())['content'] if x['_name']=='GARADACIMAB')['protein']['subunits']; fs=[''.join(s.split()) for s in d['_entity_poly.pdbx_seq_one_letter_code_can'][1:]]; print('8R8D anti-FXIIa positive control: cryo-EM resolution and Fab exact FDA prefix',d['_em_3d_reconstruction.resolution'],[(len(s),x['sequence'].startswith(s)) for x,s in zip([fda[0],fda[2]],fs)]); 
for c,h,l in [('A','H','L'),('B','E','I')]:
 m=atoms(d,c); f=atoms(d,h)+atoms(d,l); D=cdist(xyz(m),xyz(f)); print('FXIIa on-target garadacimab',c,h,l,'contact epitope size',len({m[i][0] for i in np.where(D.min(axis=1)<=4)[0]}),'closest heavy atoms',round(D.min(),2),'clashes',int((D<2).sum()));
