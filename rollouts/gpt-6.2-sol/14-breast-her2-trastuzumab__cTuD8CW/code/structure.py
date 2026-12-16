from pathlib import Path
from collections import Counter
import math,gzip,xml.etree.ElementTree as ET
import numpy as np, pandas as pd, gemmi
from scipy.spatial.distance import cdist
from scipy.optimize import least_squares
from Bio.PDB import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
A=Path(__file__).parent
q=MMCIF2Dict(str(A/'1N8Z.cif')); seq=''.join((A/'HER2.fasta').read_text().splitlines()[1:]); pdbseq=q['_entity_poly.pdbx_seq_one_letter_code_can'][2].replace('\n',''); start=seq.find(pdbseq)+1
print('Entities',q['_entity.pdbx_description'][:3]);print('HER2 exact UniProt match',start,start+len(pdbseq)-1,len(pdbseq)); assert start==23
print('Experiment',q['_exptl.method'],q['_refine.ls_d_res_high'],q['_refine.ls_R_factor_R_work'],q['_refine.ls_R_factor_R_free']); print('Assembly',q.get('_pdbx_struct_assembly_gen.asym_id_list'),q.get('_pdbx_struct_assembly_gen.oper_expression'))
b=MMCIFParser(QUIET=True).get_structure('p',str(A/'1N8Z.cif'))
for residue in list(b.get_residues()):
 if residue.id[0]!=' ':residue.parent.detach_child(residue.id)
def heavy(chains):return [a for c in chains for a in b[0][c].get_atoms() if a.element not in ('H','D')]
fab,her=heavy('AB'),heavy('C'); dd=cdist([a.coord for a in fab],[a.coord for a in her]);
def rid(a):
 r=a.parent; return (r.parent.id,r.id[1],r.id[2].strip())
def txt(a):
 r=a.parent; return f'{r.resname}{r.id[1]+(start-1 if r.parent.id=="C" else 0)}{r.id[2].strip()}'
print('HER2 author numbering alignment',dict(zip(q['_struct_ref_seq.pdbx_strand_id'],q['_struct_ref_seq.pdbx_auth_seq_align_beg'])))
for t in [3.5,4,5]:
 i,j=np.where(dd<=t); print(t,'A atom pairs',len(i),'residue pairs',len({(rid(fab[x]),rid(her[y])) for x,y in zip(i,j)}),'residues by chain',Counter(k[0] for k in {rid(fab[x]) for x in i}|{rid(her[y]) for y in j}))
i,j=np.where(dd<=4); inter={rid(fab[x]) for x in i}|{rid(her[y]) for y in j}; print('HER2 residues represented at 4 A',sorted({(her[y].parent.id[1],txt(her[y])) for y in j}));
rows=[]
for x,y in sorted(zip(i,j),key=lambda z:dd[z]):
 a,c=fab[x],her[y];rows.append((rid(a)[0],txt(a),a.name,txt(c),c.name,dd[x,y]))
print('Closest N/O examples',[r for r,(x,y) in zip(rows,sorted(zip(i,j),key=lambda z:dd[z])) if fab[x].element in 'NO' and her[y].element in 'NO'][:8]); pd.DataFrame(rows,columns=['Fab_chain','Fab_auth_res','Fab_atom','HER2_UniProt_res','HER2_atom','distance_A']).to_csv(A/'tables/1N8Z_contacts.csv',index=False)
sr=ShrakeRupley(n_points=300); sr.compute(b,level='A'); comp={chain:sum(a.sasa for a in heavy(chain)) for chain in ['AB','C']}
for name,drop in [('AB','C'),('C','AB')]:
 c=b[0].copy()
 for ch in drop:c.detach_child(ch)
 sr.compute(c,level='A'); solo=sum(a.sasa for a in c.get_atoms()); print(name,'buried SASA',solo-comp[name], 'isolated/complex',solo,comp[name]);
with gzip.open(A/'val.extra') as fd: ww=ET.parse(fd).getroot()
for k,sub in [('interface',True),('noninterface',False)]:
 rr=[float(e.get('rscc')) for e in ww.iter('ModelledSubgroup') if e.get('rscc') is not None and e.get('chain') in 'ABC' and ((e.get('chain'),int(e.get('resnum')),e.get('icode','').strip()) in inter)==sub]
 print(k,'wwPDB per-residue RSCC (descriptive)',len(rr),np.quantile(rr,[0,.25,.5,.75,1]))
# Recompute an approximate omit difference Fourier from deposited amplitudes.
s=gemmi.read_structure(str(A/'1N8Z.cif')); sf=gemmi.as_refln_blocks(gemmi.cif.read_file(str(A/'1n8z-sf.cif')))[0]
h=sf.make_miller_array(); fo=sf.make_float_array('F_meas_au'); ss=sf.make_1_d2_array(); status=np.array(list(sf.block.find_values('_refln.status'))); use=np.isfinite(fo)&(fo>0)&(ss>=1/20**2)&(ss<=1/2.52**2+1e-8)&np.isin(status,['o','f']); h,fo,ss,status=h[use],fo[use],ss[use],status[use]; work=status=='o'; free=status=='f';print('Measured reflections used work/free',sum(work),sum(free))

def calc(model):
 d=gemmi.DensityCalculatorX(); d.d_min=2.52; d.rate=2; d.set_grid_cell_and_spacegroup(s); d.put_model_density_on_grid(model); grid=gemmi.transform_map_to_f_phi(d.grid,half_l=True); fc=grid.get_value_by_hkl(np.ascontiguousarray(h)); am=np.abs(fc)
 fit=least_squares(lambda p: (np.exp(p[0]+p[1]*ss[work])*am[work]-fo[work]),[0,0]); scaled=np.exp(fit.x[0]+fit.x[1]*ss)*am
 return fc,scaled

def rvals(f): return [sum(abs(fo[m]-f[m]))/sum(fo[m]) for m in (work,free)]
full=s[0].clone(); fc,amp=calc(full); print('Independent approximate work/free residual (no bulk-solvent correction)',rvals(amp));
omit=full.clone(); lost=[]; retained=[]
for c in omit:
 for r in c:
  key=(c.name,r.seqid.num,r.seqid.icode.strip());
  if key not in inter:continue
  for ii in range(len(r)-1,-1,-1):
   a=r[ii]
   if a.name in ['CA','C','N','O']: retained.append(a.pos);continue
   lost.append((key,a.name,gemmi.Position(a.pos.x,a.pos.y,a.pos.z))); del r[ii]
fc0,amp0=calc(omit); print('Omit work/free residual',rvals(amp0),'side-chain atoms removed',len(lost));
mtz=gemmi.Mtz(with_base=True); mtz.spacegroup=s.find_spacegroup(); mtz.set_cell_for_all(s.cell);mtz.add_dataset('approx omit');mtz.add_column('DF','F');mtz.add_column('PHI','P'); dif=fo[work]-amp0[work];phi=np.angle(fc0[work],deg=True)+180*(dif<0);mtz.set_data(np.column_stack([h[work],abs(dif),phi]).astype('float32')); grid=mtz.transform_f_phi_to_map('DF','PHI',sample_rate=3);grid.normalize();
for ch in ['A','B','C']:
 vals=np.array([grid.interpolate_value(pos) for k,n,pos in lost if k[0]==ch]); print('omitted atom centers',ch,len(vals),'median z',np.median(vals),'>2 sigma',sum(vals>2));
rng=np.random.default_rng(2064); noise=[grid.interpolate_value(gemmi.Fractional(*p)) for p in rng.random((len(lost)*50,3))];print('uniform unit-cell reference median, fraction >2 sigma',np.median(noise),np.mean(np.array(noise)>2));
