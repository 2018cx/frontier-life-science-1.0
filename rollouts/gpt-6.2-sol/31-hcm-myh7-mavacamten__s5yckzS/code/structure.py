from pathlib import Path
import gemmi,numpy as np,csv,gzip,xml.etree.ElementTree as ET
from scipy.spatial.distance import cdist
from rdkit import Chem
D=Path('/app/data/raw'); T=Path('/app/analysis/tables'); seq=''.join((D/'MYH7.fasta').read_text().splitlines()[1:]);
b=gemmi.cif.read(str(D/'XB2.cif')).sole_block(); print('CCD identifiers',[(x[0],x[1]) for x in b.find(['_pdbx_chem_comp_descriptor.type','_pdbx_chem_comp_descriptor.descriptor']) if x[0] in ('InChI','InChIKey')]);m=Chem.SDMolSupplier(str(D/'mavacamten.sdf'))[0];print('PubChem SDF',Chem.MolToInchiKey(m),'heavy atoms',m.GetNumHeavyAtoms())
ids=['9GZ2','9GZ1','9YP9','9YR7','8QYR','8QYQ','9YOP','9YRG','8ACT','9I8P','8EFD','8EFH']; loaded={}
for p in ids:
 b=gemmi.cif.read(str(D/(p+'.cif.gz'))).sole_block(); s=gemmi.make_structure_from_block(b);s.merge_chain_parts();model=s[0];
 refs={};
 for auth,acc in b.find(['_struct_ref_seq.pdbx_strand_id','_struct_ref_seq.pdbx_db_accession']):refs.setdefault(auth,set()).add(acc)
 print(p,'references',refs,'resolution',b.find_value('_em_3d_reconstruction.resolution') or b.find_value('_refine.ls_d_res_high'))
 loaded[p]=(model,refs,b)

def heavy(r):return [a for a in r if a.element.name not in ('H','D') and a.altloc in ('\x00','A')]
def xyz(atoms):return np.array([[a.pos.x,a.pos.y,a.pos.z] for a in atoms])
def dist(u,v):return cdist(xyz(u),xyz(v)).min() if u and v else np.nan
def rd(r):return gemmi.find_tabulated_residue(r.name).one_letter_code.upper()
def aa_res(c):return [r for r in c if r.het_flag=='A' and rd(r) in 'ACDEFGHIKLMNPQRSTVWY' and 1<=r.seqid.num<=1016]
def chain(p,c):return next(x for x in loaded[p][0] if x.name==c)
def ca(c):return {r.seqid.num:xyz([a])[0] for r in aa_res(c) if (a:=r.find_atom('CA','*'))}
contacts={};cofactors={'ADP','PO4','BEF','MG'}
for p in ids[:6]:
 model,refs,b=loaded[p]
 for c in model:
  for l in [r for r in c if r.name=='XB2']:
   a=heavy(l); same=aa_res(c); consistency=sum(seq[r.seqid.num-1]==rd(r) for r in same); pp=[]
   for k in model:
    for r in aa_res(k):
     d=dist(a,heavy(r));
     if d<=4:pp.append((k.name,r.seqid.num,r.name,round(d,2)))
   other=[a for k in model if k.name!=c.name for r in aa_res(k) for a in heavy(r)]
   co={r.name:round(dist(a,heavy(r)),2) for r in c if r.name in cofactors}
   contacts[p,c.name]={n for x,n,aa,d in pp if x==c.name}; print('POSE',p,c.name,'match human',consistency,len(same),'atoms',len(a),'occupancy',sorted(set(x.occ for x in a)),'contacts',pp,'other-chain min',round(dist(a,other),2),'cofactors Å',co)
   val=D/(p.lower()+'_validation.xml.gz')
   if val.exists():
    vr=ET.fromstring(gzip.open(val).read()); rows=[x.attrib for x in vr.iter('ModelledSubgroup') if x.get('resname')=='XB2' and x.get('chain')==c.name]; print('validation',p,c.name,rows)

def align(ref,mov,nums):
 x=np.array([ref[n] for n in nums]);y=np.array([mov[n] for n in nums]); xm=x.mean(0);ym=y.mean(0);U,S,Vh=np.linalg.svd((y-ym).T@(x-xm));flip=np.diag([1,1,np.linalg.det(U@Vh)]); R=U@flip@Vh;return R,xm-ym@R

def rms(a,b):return np.sqrt(np.mean(np.sum((a-b)**2,axis=-1)))
ref=ca(chain('9GZ2','A')); g=next(r for r in chain('9GZ2','A') if r.name=='XB2'); refpose={a.name:xyz([a])[0] for a in heavy(g)}
for p in ids:
 model,refs,_=loaded[p]
 for c in model:
  if not refs.get(c.name,set())&{'P12883','Q9BE39'}:continue
  mc=ca(c); inds=sorted(ref.keys()&mc.keys()); fit=[i for i in inds if 30<=i<=650];lev=[i for i in inds if 755<=i<=780]
  if len(fit)<100:continue
  R,t=align(ref,mc,fit); X=lambda q:np.array([ref[i] for i in q]);Y=lambda q:np.array([mc[i] for i in q])@R+t
  angle=lambda v,w:np.degrees(np.arccos(np.clip(np.dot(v,w)/np.linalg.norm(v)/np.linalg.norm(w),-1,1)))
  v=[i for i in inds if 710<=i<=718]
  ang=angle(X(lev).mean(0)-X(v).mean(0),Y(lev).mean(0)-Y(v).mean(0)) if lev and v else np.nan
  l=next((r for r in c if r.name=='XB2'),None); lp={a.name:xyz([a])[0] for a in heavy(l)} if l else {}; common=sorted(refpose.keys()&lp.keys()); pr=rms(np.array([refpose[n] for n in common]),np.array([lp[n] for n in common])@R+t) if common else np.nan
  print('FIT',p,c.name,'n core/lever',len(fit),len(lev),'CA core RMSD',round(rms(X(fit),Y(fit)),2),'lever RMSD',round(rms(X(lev),Y(lev)),2) if lev else None,'lever angle',round(ang,1),'ligand RMSD',round(pr,2))

import collections
human={k:v for k,v in contacts.items() if 'P12883' in loaded[k[0]][1][k[1]]}
print('human contact frequencies',collections.Counter(n for ns in human.values() for n in ns),'consensus',sorted(set.intersection(*human.values())))
with (T/'clinical_variants.tsv').open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
for vid in ['14087','14089','14104','14098','43088']:
 r=next(x for x in rows if x['id']==vid); resid=next((x for x in aa_res(chain('9GZ2','A')) if x.seqid.num==int(r['aa'])),None); print('anchor to XB2',r['change'],round(dist(heavy(resid),heavy(g)),2) if resid else 'not modeled')
# Transfer the reference ligand into comparison structures rigidly. Clashes test
# compatibility of the unchanged 9GZ2 pose, not binding affinity or induced fit.
for p in ['9GZ2','9YP9','9YR7','9YOP','9YRG','8ACT','9I8P','8EFD','8EFH']:
 targets=[k for k,v in loaded[p][1].items() if 'P12883' in v]
 for c in targets:
  cc=chain(p,c);mc=ca(cc);inds=sorted(ref.keys()&mc.keys()); aa=[(r,a) for r in aa_res(cc) for a in heavy(r)];
  for name,low,high in (('core',30,650),('N_terminus',38,185)):
   fit=[i for i in inds if low<=i<=high];R,t=align(ref,mc,fit); v=cdist(np.array(list(refpose.values())),xyz([a for r,a in aa])@R+t); ii,jj=np.where(v<2.0)
   print('TRANSPLANT',p,c,name,'nearest Å',round(v.min(),2),'pairs under 2 Å',len(ii),'residues',sorted({aa[j][0].seqid.num for j in jj}))
