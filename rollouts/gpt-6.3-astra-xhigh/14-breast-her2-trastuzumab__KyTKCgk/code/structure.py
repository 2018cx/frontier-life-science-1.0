import gemmi as g,numpy as np,pandas as pd,os
from pathlib import Path
from Bio.PDB import PDBParser,ShrakeRupley
from scipy.spatial import cKDTree
from itertools import product
os.chdir(Path(__file__).resolve().parent)
seq=pd.read_csv('raw/thera.csv',usecols=['Therapeutic','HeavySequence','LightSequence']).set_index('Therapeutic')
ref=''.join(open('raw/P04626.fasta').read().splitlines()[1:]);print('P04626',len(ref))
for k in ('Trastuzumab','Pertuzumab'):
 print('both sequences identical with',k,seq.index[(seq==seq.loc[k]).all(axis=1)].tolist())
sets={}; patches={}
for code,rc,lc,hc,drug,offset in [('1N8Z','C','A','B','Trastuzumab',22),('6OGE','A','D','E','Trastuzumab',0),('6OGE','A','B','C','Pertuzumab',0)]:
 path='raw/'+code+'.pdb';s=g.read_structure(path);print(code,drug,'resolution',s.resolution)
 sq={e.name:g.one_letter_code(e.full_sequence) for e in s.entities}; target=sq[rc]
 print('HER2 declared vs 23+',len(target),sum(a==b for a,b in zip(target,ref[22:])),[(i,u,v) for i,(u,v) in enumerate(zip(target,ref[22:]),23) if u!=v])
 model=PDBParser(QUIET=True).get_structure(code,path)[0]
 for ch in list(model):
  if ch.id not in (rc,lc,hc): model.detach_child(ch.id);continue
  for r in list(ch):
   if r.id[0]!=' ':ch.detach_child(r.id)
   else:
    for atom in list(r):
     if atom.element in ('H','D'):r.detach_child(atom.id)
 for c,domain in [(lc,'LightSequence'),(hc,'HeavySequence'),(rc,'target')]:
  want=seq.at[drug,domain] if c!=rc else ref[22:22+len(target)]
  print(c,domain,'declared matching/length',sum(a==b for a,b in zip(want,sq[c])),len(want))
  start=23 if c==rc and offset==0 else 1
  if c==rc:
   obs=[(r.id[1]-start,g.find_tabulated_residue(r.resname).one_letter_code) for r in model[c] if 0<=r.id[1]-start<len(want)]
  else:
   # Both variable domains have complete backbones; the other Fab has insertion codes.
   obs=list(enumerate(g.find_tabulated_residue(r.resname).one_letter_code for r in model[c]))[:len(want)]
  print('observed aligned position matches / modeled',sum(aa==want[i] for i,aa in obs),len(obs),'insertions',sum(r.id[2]!=' ' for r in model[c]))
  assert all(aa==want[i] for i,aa in obs)
 atoms=lambda chains:[a for c in chains for a in model[c].get_atoms()];A=atoms(rc);B=atoms(lc+hc)
 xyz=lambda l: np.array([x.coord for x in l],dtype=float); pos=lambda a:a.parent.id[1]; cid=lambda a:a.parent.parent.id
 d=cKDTree(xyz(A)).sparse_distance_matrix(cKDTree(xyz(B)),6.,output_type='ndarray')
 rows=[]
 for i,j,r in d:
  a,b=A[i],B[j];rows.append([cid(a),a.parent.resname,pos(a)+offset,a.id,cid(b),b.parent.resname,pos(b),b.id,r])
 f=pd.DataFrame(rows,columns='rec aa site atom fab aaFab siteFab atomFab dist'.split()).sort_values('dist'); f.to_csv('out/'+code+drug+'_pairs.tsv',sep='\t',index=False)
 for cutoff in [4,4.5,5,6]:
  ff=f[f.dist<=cutoff];sites=set(ff.site);sets[code,drug,cutoff]=sites
  print(cutoff,'atoms, residue pairs, rec sites, Fab sites, atoms/chain',len(ff),len(ff.drop_duplicates(['site','fab','siteFab'])),len(sites),len(ff.drop_duplicates(['fab','siteFab'])),ff.fab.value_counts().to_dict())
  if cutoff==4.5:
   print('sites',sorted(sites), 'Fab',ff.groupby('fab').siteFab.apply(lambda x:sorted(set(x))).to_dict(),'closest',ff.dist.min())
   print(ff[(ff.atom.str.startswith(('N','O')))&(ff.atomFab.str.startswith(('N','O')))&(ff.dist<=3.5)].head(5).to_string(index=False))
   patches[code,drug]=[xyz([a for a in A if pos(a)+offset in sites and a.id=='CA']),xyz([b for b in B if (cid(b),pos(b)) in set(zip(ff.fab,ff.siteFab)) and b.id=='CA']),xyz([b for b in B if b.id=='CA'])]
 if code=='1N8Z':
  sr=ShrakeRupley(probe_radius=1.4,n_points=480);sr.compute(model);bound=[sum(a.sasa for a in l) for l in [A,B]]
  m=model.copy();m.detach_child(rc);sr.compute(m);sr.compute(model[rc]);free=[sum(a.sasa for a in A),sum(a.sasa for a in m.get_atoms())];print('SASA free,bound,loss,mean',free,bound,np.subtract(free,bound),np.mean(np.subtract(free,bound)))
for cutoff in [4,4.5,5,6]:
 a,b,c=[sets[k[0],k[1],cutoff] for k in [('1N8Z','Trastuzumab'),('6OGE','Trastuzumab'),('6OGE','Pertuzumab')]]
 print(cutoff,'intersection, union, Jaccard, intersection with other Fab',len(a&b),len(a|b),len(a&b)/len(a|b),len(a&c))
grid=g.read_ccp4_map('raw/emd_ccp.gz',setup=True).grid
print('map mean std origin=0 grid',grid.shape,grid.array.mean(),grid.array.std())
rng=np.random.default_rng(556);directions=rng.normal(size=(500,3)); directions/=np.linalg.norm(directions,axis=1)[:,None]
for desc,coords in zip(['receptor patch','Fab patch','all Fab'],patches['6OGE','Trastuzumab']):
 measure=lambda xyz:grid.interpolate_position_array(xyz).mean()
 null=np.array([measure(coords+8*shift) for shift in directions]);v=measure(coords)
 print('EM',desc,len(coords),v,'8A null median,p95,max',np.quantile(null,[.5,.95,1]),'exceed',sum(null>=v))
# Fourier model check. Use observed amplitudes, scaling per resolution shell using working reflections only.
s=g.read_structure('raw/1N8Z.pdb');rc=g.cif.read('raw/1n8z-sf.cif.gz').sole_block().get_mmcif_category('_refln.')
hkl=np.array([rc['index_'+k] for k in 'hkl'],dtype='i4').T.copy();fo=np.array(rc['F_meas_au'],float);d=s.cell.calculate_d_array(hkl);test=np.array(rc['status'])=='f';mask=np.isfinite(fo)&(d>=2.52)&(d<=6);print('fo d range',np.min(d),np.max(d),'kept',mask.sum(),'free',sum(test&mask))
hkl,fo,d,test=hkl[mask],fo[mask],d[mask],test[mask];shell=np.digitize(1/d**2,np.linspace(1/36,1/2.52**2,16)[1:-1]);work=~test

def fc(chains,vec=(0,0,0)):
 m=s[0].clone()
 for i in reversed(range(len(m))):
  if m[i].name not in chains:del m[i]
  else:
   for r in m[i]:
    for a in r:a.pos+=g.Position(*vec)
 calc=g.DensityCalculatorX();calc.d_min=2.5;calc.rate=1.65;calc.set_grid_cell_and_spacegroup(s);calc.put_model_density_on_grid(m)
 return g.transform_map_to_f_phi(calc.grid).get_value_by_hkl(hkl)

def score(f):
 a=np.abs(f);by=lambda z:np.bincount(shell[work],weights=z[work]);a=a*(by(fo*a)/by(a**2))[shell];return np.sum(abs(fo[test]-a[test]))/np.sum(fo[test]),np.corrcoef(fo[test],a[test])[0,1]
rec=fc('C');fab=fc('AB'); print('R-like and correlation free: whole, no Fab, no HER2',score(rec+fab),score(rec),score(fab))
for amt in [2,8]:
 print('translations',amt,np.array([score(rec+fc('AB',axis*sign*amt)) for axis in np.eye(3) for sign in (-1,1)]))
