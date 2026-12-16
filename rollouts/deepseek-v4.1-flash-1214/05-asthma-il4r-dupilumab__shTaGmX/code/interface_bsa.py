import copy
from Bio.PDB import Structure,Model,Chain
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
AA3={'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'}
def copyres(r):
 o=copy.deepcopy(r)
 for a in list(o):
  if o.id[0]!=' ' or a.get_altloc() not in ('',' ','A'):o.detach_child(a.id)
 return o
def make(path,ids):
 st=MMCIFParser(QUIET=True).get_structure('x',path)[0]
 out=Structure.Structure('x');m=Model.Model(0);out.add(m)
 for id in ids:
  c=Chain.Chain(id);m.add(c)
  for r in st[id].get_residues():
   if r.id[0]==' ' and r.resname in AA3:c.add(copyres(r))
 return out
def rec_sasa(path,rec,parts):
 solo=make(path,[rec]); ShrakeRupley(probe_radius=1.4,n_points=100).compute(solo,level='R')
 base={(r.id[1],r.resname):r.sasa for r in solo[0][rec]}
 complex_=make(path,[rec]+parts);ShrakeRupley(probe_radius=1.4,n_points=100).compute(complex_,level='R')
 vals={k:max(0,base[k]-r.sasa) for r in complex_[0][rec] for k in [(r.id[1],r.resname)]}
 return base,vals
for fn,rec,parts in [('6wgl','C',['A','B']),('1iar','B',['A']),('3bpo','B',['A'])]:
 b,v=rec_sasa('/app/analysis/'+fn+'.cif',rec,parts)
 print(fn,'receptor BSA',round(sum(v.values()),1),'residues BSA>1',sum(x>1 for x in v.values()),'BSA residues top',sorted([(round(x,1),k[1],k[0]) for k,x in v.items()],reverse=True)[:8])
 with open('/app/analysis/bsa_'+fn+'.tsv','w') as f:
  f.write('pdb\tpdb_resnum\tresname\treceptor_BSA_A2\n')
  for k,x in sorted(v.items(),key=lambda z:z[1],reverse=True):f.write(f'{fn}\t{k[0]}\t{k[1]}\t{x:.3f}\n')
