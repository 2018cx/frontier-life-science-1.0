import gemmi as gm, numpy as np, pandas as pd, copy
from Bio import SeqIO, Align
from Bio.PDB import MMCIFParser, Superimposer, ShrakeRupley
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial import cKDTree
from pathlib import Path
root=Path('/app/data/raw')
def fasta(n):return str(SeqIO.read(root/(n+'.fasta'),'fasta').seq)
r=fasta('P24394');ect=r[25:232];thera=pd.read_csv(root/'thera.csv',encoding='latin1',usecols=[0,6,7]);drug=thera[thera.iloc[:,0].str.lower()=='dupilumab'].iloc[0]
ref=dict(A=drug.HeavySequence,B=drug.LightSequence)
al=Align.PairwiseAligner(mode='local',match_score=2,mismatch_score=-1,open_gap_score=-8,extend_gap_score=-1)
def align(ref,s,shift=0):
 # mmCIF label_seq_id starts at 1 and indexes the full entity sequence, including unobserved residues.
 m={int(j)+1:int(i)+1+shift for i,j in zip(*al.align(ref,s)[0].indices) if min(i,j)>=0}
 print('aligned',len(m),'of',len(ref),'substitutions',[(ref[i-1-shift]+str(i)+s[j-1]) for j,i in m.items() if ref[i-1-shift]!=s[j-1]])
 return m
def atoms(chs):return [a for c in chs for a in c.get_atoms() if a.parent.id[0]==' ' and a.element not in ['H','D'] and a.occupancy>0]
def xyz(a):return np.array([x.coord for x in a],float)
def info(x):return x.parent.parent.id+':'+x.parent.resname+str(x.parent.id[1])+':'+x.name
contacts={}; cl=[];foot=[]; sr=ShrakeRupley(n_points=400)
for code in ['6WGL','3BPN','3BPO','3BPL','1IAR']:
 f=root/(code+'.cif');d=MMCIF2Dict(f);model=MMCIFParser(QUIET=True,auth_residues=False).get_structure(code,f)[0];fab=code=='6WGL';rec='C' if fab else 'B';other='AB' if fab else 'A';print('\n',code,d['_exptl.method'],d['_refine.ls_d_res_high'],d['_refine.ls_R_factor_R_free'])
 seq={k:s.replace('\n','') for k,s in zip(d['_entity_poly.pdbx_strand_id'],d['_entity_poly.pdbx_seq_one_letter_code_can'])};mp=align(ect,seq[rec],25)
 from Bio.SeqUtils import seq1
 for k in seq:
  assert all(seq[k][x.id[1]-1]==seq1(x.resname) for x in model[k] if x.id[0]==' '), (k,code)
 print('verified observed amino acids against label_seq_id')
 if fab:
  for k,v in ref.items():
   assert seq[k].startswith(v) and all(model[k].has_id(i+1) for i in range(len(v)));print('exact variable match',k,len(v))
  print('paired prefix matches',thera[thera.apply(lambda x: str(x.iloc[1])==ref['A'] and str(x.iloc[2])==ref['B'],axis=1)].iloc[:,0].tolist())
 else:align(fasta('P35225' if code=='3BPO' else 'P05112'),seq['A'])
 a=atoms([model[rec]]);b=atoms([model[k] for k in other]);ca={mp[x.parent.id[1]]:x for x in a if x.name=='CA' and x.parent.id[1] in mp};print('mapped CA',len(ca));dist=cKDTree(xyz(a)).sparse_distance_matrix(cKDTree(xyz(b)),5,output_type='coo_matrix');contacts[code]={}
 for cut in [3.5,4,4.5,5]:
  sel=dist.data<=cut; ps={mp[a[i].parent.id[1]] for i in dist.row[sel]};contacts[code][cut]=ps
  print(cut,len(ps),'res',sel.sum(),'pairs',sorted(ps));
  if cut!=4.5:continue
  for i,j,dd in zip(dist.row[sel],dist.col[sel],dist.data[sel]):foot.append([code,mp[a[i].parent.id[1]],info(a[i]),info(b[j]),dd])
  print('A82 to partner min',cKDTree(xyz(b)).query(xyz([x for x in a if mp.get(x.parent.id[1])==82]))[0].min())
 if fab:
  sel=dist.data<=4.5;fca=ca; fv=[x for x in b if x.parent.id[1]<=len(ref[x.parent.parent.id])];fs=cKDTree(xyz(fv));print('variable vs total pairs',sum(b[i] in fv for i in dist.col[sel]),sel.sum());print('Fab contacts by chain',pd.Series([b[i].parent.parent.id for i in dist.col[sel]]).value_counts().to_dict())
  sr.compute(model,level='C');bound=model['C'].sasa;sr.compute(model['C'],level='C');print('receptor area lost',model['C'].sasa-bound)
  rb=gm.as_refln_blocks(gm.cif.read(str(root/'6wgl-sf.cif')))[0];grid=rb.transform_f_phi_to_map('pdbx_FWT','pdbx_PHWT',sample_rate=4);grid.normalize();print('map',grid.shape,'nFobs',np.isfinite(rb.make_float_array('F_meas_au')).sum())
  for label,at,idx in [('rec',a,dist.row[sel]),('Fab',b,dist.col[sel])]:
   X=xyz(at)[np.unique(idx)];dens=lambda v:grid.interpolate_position_array(v);obs=dens(X);rng=np.random.default_rng(89);null=[np.median(dens(X+rng.uniform(-50,50,3))) for i in range(500)];print(label,len(X),'map median sigma',np.median(obs),'fraction above 1',np.mean(obs>1),'shift null median,99th,max',np.quantile(null,[.5,.99,1]))
 else:
  for how in ['all','D1','offsite']:
   common=sorted(set(fca)&set(ca)); common=[i for i in common if how=='all' or (how=='D1' and i<=120) or (how=='offsite' and i not in ps|contacts['6WGL'][4.5])];sup=Superimposer();sup.set_atoms([fca[i] for i in common],[ca[i] for i in common]);rot,t=sup.rotran; X=xyz(b)@rot+t; dd=fs.query(X)[0]; counts=cKDTree(X).count_neighbors(fs,2); du=np.sum(dd<2);nres=len({x.parent.id for x,y in zip(b,dd) if y<2});native=cKDTree(xyz(a)).count_neighbors(cKDTree(xyz(b)),2);shift=cKDTree(X+40*(X.mean(0)-xyz(fv).mean(0))/np.linalg.norm(X.mean(0)-xyz(fv).mean(0))).count_neighbors(fs,2)
   print(code,how,len(common),round(sup.rms,3),counts,du,nres,'native',native,'shift',shift);cl.append([code,how,len(common),sup.rms,counts,du,nres,native,shift])
for cut in [3.5,4,4.5,5]:
 F,L4,L13=[contacts[x][cut] for x in ['6WGL','3BPN','3BPO']];common=L4&L13;print('cut',cut,'shared',len(common),'overlaps',len(F&L4),len(F&L13),len(F&common),[r[i-1]+str(i) for i in sorted(F&common)],'all structures',sorted(set.intersection(*(a[cut] for a in contacts.values()))))
pd.DataFrame(foot,columns=['PDB','P24394','receptor_label','partner_label','dist']).to_csv('tables/contact.tsv',sep='\t',index=False);pd.DataFrame(cl,columns='PDB fit n rmsd pairs_lt2 cytokine_atoms cytokine_residues native_pairs shift_pairs'.split()).to_csv('tables/clash.tsv',sep='\t',index=False)
