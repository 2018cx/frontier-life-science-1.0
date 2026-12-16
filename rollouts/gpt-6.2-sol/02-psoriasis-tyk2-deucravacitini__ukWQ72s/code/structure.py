import re,gzip,xml.etree.ElementTree as ET
import numpy as np,gemmi
from scipy.spatial.distance import cdist
from Bio import Align
from Bio.Align import substitution_matrices
from rdkit import Chem

def block(file):return gemmi.cif.read_file(file).sole_block()
def coord(a):return [a.pos.x,a.pos.y,a.pos.z]
def heavy(r):return [a for a in r if a.element.atomic_number>1 and a.altloc in ('\x00','A',' ')]
def struct(file):return gemmi.make_structure_from_block(block(file))
def lig(s,name,chain):return next(r for c in s[0] if c.name==chain for r in c if r.name==name and r.entity_type!=gemmi.EntityType.Polymer)
def polymer(s,c,lo=-1,hi=2000):return {r.seqid.num:r for ch in s[0] if ch.name==c for r in ch.get_polymer() if lo<=r.seqid.num<=hi and r.find_atom('CA','\x00')}
def ca(r):return coord(r.find_atom('CA','\x00'))
def rkey(r):return f'{r.name}{r.seqid.num}'
def seq(f):return ''.join(open(f).read().splitlines()[1:])
def fit(a,b):
 a0=a.mean(0); b0=b.mean(0); u,d,v=np.linalg.svd((a-a0).T@(b-b0)); rot=u@np.diag([1.,1.,np.linalg.det(u@v)])@v; return lambda p: (p-a0)@rot+b0

t=struct('pdb.raw'); tblock=block('pdb.raw'); sf=block('pdb221.raw')
print(tblock.find_value('_exptl.method'),t.resolution,'Rwork/Rfree',tblock.find_value('_refine.ls_R_factor_R_work'),tblock.find_value('_refine.ls_R_factor_R_free'))
print('structure title (ligand naming provenance):',tblock.find_value('_struct.title').strip(';\n'))
print('UniProt alignment',list(tblock.find_values('_struct_ref_seq.db_align_beg')),list(tblock.find_values('_struct_ref_seq.db_align_end')))
print('deposited reflections with measured amplitudes',sum(i not in ('?','.') for i in sf.find_values('_refln.F_meas_au')))
ccd=block('lb7.raw'); mol=Chem.SDMolSupplier('drug.raw',removeHs=False)[0]; ss=next(row[1] for row in ccd.find(['_pdbx_chem_comp_descriptor.type','_pdbx_chem_comp_descriptor.descriptor']) if row[0]=='SMILES_CANONICAL').strip('"'); ccdmol=Chem.MolFromSmiles(ss)
print('drug and CCD exact InChI',Chem.MolToInchi(mol),Chem.MolToInchi(ccdmol),sep='\n'); print('isotopes',[(a.GetSymbol(),a.GetIsotope(),a.GetNeighbors()[0].GetSymbol(),a.GetNeighbors()[0].GetIdx()) for a in mol.GetAtoms() if a.GetIsotope()]);
noiso=Chem.Mol(mol)
for a in noiso.GetAtoms():a.SetIsotope(0)
print('isotope-stripped canonical heavy graph',Chem.MolToSmiles(Chem.RemoveHs(noiso))); assert Chem.MolToSmiles(Chem.RemoveHs(noiso))==Chem.MolToSmiles(ccdmol)
with gzip.open('pdbval.raw') as f:
 for n in ET.parse(f).getroot().findall('ModelledSubgroup'):
  if n.attrib.get('resname')=='LB7':print('wwPDB validation',*(n.attrib[k] for k in ['chain','rscc','rsr','avgoccu']))
contacts={}
for ch in ['A','B']:
 pr=polymer(t,ch); rr=lig(t,'LB7',ch); la=heavy(rr); xyz=np.array([coord(a) for a in la]); print('ligand',ch,'heavy atoms',len(la),'direct occupancy',sorted(set(a.occ for a in la)), 'coordinate nuclei',sorted({a.element.name for a in rr}))
 cs={}
 for i,r in pr.items():
  pa=heavy(r); d=cdist(xyz,np.array([coord(a) for a in pa])); u,v=np.unravel_index(d.argmin(),d.shape)
  if d[u,v]<=4.:cs[i]=d[u,v]
  polar=[(round(d[u,v],3),la[u].name,pa[v].name) for u,v in zip(*np.where(d<=3.5)) if la[u].element.name in 'NO' and pa[v].element.name in 'NO']
  if polar:print('polar candidate',ch,rkey(r),polar)
 contacts[ch]=set(cs); print('pocket',ch,[(rkey(pr[i]),round(d,3)) for i,d in cs.items()]); print('I684 min distance',ch,round(cdist(xyz,[coord(a) for a in heavy(pr[684])]).min(),2))
shared=sorted(contacts['A']&contacts['B']); print('shared contacts',len(shared),shared)
pr=polymer(t,'A',589,869); apo=polymer(t,'B',589,869); cp=sorted(pr.keys()&apo.keys()); la=heavy(lig(t,'LB7','A')); lb={a.name:coord(a) for a in heavy(lig(t,'LB7','B'))}; xyz=np.array([coord(a) for a in la]); u=fit(np.array([ca(apo[i]) for i in cp]),np.array([ca(pr[i]) for i in cp])); lrm=np.sqrt(np.mean(np.sum((u(np.array([lb[a.name] for a in la]))-xyz)**2,axis=1))); print('same crystal chain B to chain A ligand RMSD',len(cp),round(lrm,3))

def alignment(s1,s2,o1,o2):
 aligner=Align.PairwiseAligner(); aligner.substitution_matrix=substitution_matrices.load('BLOSUM62');aligner.open_gap_score=-10;aligner.extend_gap_score=-.5
 aln=aligner.align(s1,s2)[0]; return {i+o1:j+o2 for a,b in zip(*aln.aligned) for i,j in zip(range(*a),range(*b))}
tseq=seq('tyk2.raw'); jseq=[seq(k+'.raw') for k in ('tyk2','jak1','jak2','jak3')];
# Rigid comparison only: compare chain-matched TYK2 pose to alternate observed or predicted pocket geometry.
print('JH2 ligand transfer by sequence matched CA fit; possible steric conflict is heavy-atom distance <2.0 A')
for fil,isl,i,lo,hi in [('4OLI.raw',False,0,575,869),('3ZON.raw',False,0,575,869),('4L00.raw',False,1,561,860),('4L01.raw',False,1,561,860),('4FVP.raw',False,2,536,812),('5UT3.raw',False,2,536,812),('afjak1.cif',True,1,561,860),('afjak2.cif',True,2,536,812),('afjak3.cif',True,3,515,795)]:
 aln=alignment(tseq[574:869],jseq[i][lo-1:hi],575,lo); ss=struct(fil); pp=polymer(ss,'A',lo,hi); paired=np.array([(a,b) for a,b in aln.items() if a in pr and b in pp]);
 print(fil,'resolution',ss.resolution,'sequence pocket identity',sum(tseq[j-1]==jseq[i][aln[j]-1] for j in shared if j in aln),'/',len(shared), 'mapped observed',sum(j in aln and aln[j] in pp for j in shared));
 print('mapped pocket',[(j, rkey(pp[aln[j]]) if j in aln and aln[j] in pp else None) for j in shared]);
 if isl:print('AlphaFold pocket pLDDT median/min',np.median(bf:=[pp[aln[j]].find_atom('CA','\x00').b_iso for j in shared if j in aln and aln[j] in pp]),min(bf));
 ts=np.array([ca(pr[a]) for a,b in paired]); ps=np.array([ca(pp[b]) for a,b in paired]); matoms=[(r,a) for r in pp.values() for a in heavy(r)]; mpos=[coord(a) for r,a in matoms];
 for label,fitidx in [('global robust',np.arange(len(ts))),('local',np.flatnonzero(np.isin(paired[:,0],shared)))]:
  if label.startswith('global'):
   for _ in range(4):
    fun=fit(ps[fitidx],ts[fitidx]); fitidx=np.flatnonzero(np.linalg.norm(fun(ps)-ts,axis=1)<3)
  fun=fit(ps[fitidx],ts[fitidx]); rms=np.sqrt(np.mean(np.sum((fun(ps[fitidx])-ts[fitidx])**2,axis=1))); distances=cdist(xyz,fun(np.array(mpos)));
  cl=np.where(distances<2.)
  minpairs={rkey(matoms[b][0]): min(distances[:,j].min() for j,(r,a) in enumerate(matoms) if r.seqid.num==matoms[b][0].seqid.num) for b in set(cl[1])}; print(label,len(fitidx),round(rms,2),'unique ligand atoms <2A',len(set(cl[0])), 'clashes',[(q,round(z,2)) for q,z in sorted(minpairs.items(),key=lambda x:x[1])]);
  if label=='global robust' and fil in ('3ZON.raw','5UT3.raw'):
   pass
# Same non-drug ligand IK1 as positive benchmark for the two JH2 folds: compare its position after local alignment.
s1,s2=struct('3ZON.raw'),struct('5UT3.raw'); p1,p2=polymer(s1,'A'),polymer(s2,'A'); a=alignment(tseq[574:869],jseq[2][535:812],575,536); good=[j for j in shared if j in p1 and j in a and a[j] in p2]; ff=fit(np.array([ca(p2[a[i]]) for i in good]),np.array([ca(p1[i]) for i in good])); la1={a.name:coord(a) for a in heavy(lig(s1,'IK1','A'))}; la2={a.name:coord(a) for a in heavy(lig(s2,'IK1','A'))}; ids=sorted(set(la1)&set(la2)); print('IK1 common ligand pose control',len(ids), 'RMSD',round(np.sqrt(np.mean(np.sum((ff(np.array([la2[i] for i in ids]))-np.array([la1[i] for i in ids]))**2,1))),2));
# Experimental map sanity check. Standard deposited map uses model phases; this is not an omit test.
for fname in ['pdb_map','pdb_diff']:
 grid=gemmi.read_ccp4_map(fname+'.raw',setup=True).grid; aa=np.array(grid,copy=False); mu=aa.mean(); sd=aa.std(); print(fname,'whole-grid mean,sigma',mu,sd)
 rand=np.random.default_rng(4821); vec=rand.normal(size=(500,3)); vec/=np.linalg.norm(vec,axis=1)[:,None]
 for ch in ('A','B'):
  a=np.array([coord(a) for a in heavy(lig(t,'LB7',ch))]); f=lambda p: np.array([(grid.interpolate_value(gemmi.Position(*q))-mu)/sd for q in p]); obs=f(a); heads=[np.median(f(a+5*v)) for v in vec]; print(ch,'ligand heavy-atom map sigma quantiles',np.quantile(obs,[0,.25,.5,.75,1]).round(2).tolist(),'median sigma for rigid translations 5A',np.quantile(heads,[.05,.5,.95]).round(2).tolist())
