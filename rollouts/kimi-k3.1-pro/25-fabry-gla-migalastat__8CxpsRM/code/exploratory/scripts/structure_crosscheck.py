from pathlib import Path
import gemmi,numpy as np,pandas as pd,json
RAW=Path('/app/data/raw');DER=Path('/app/data/derived')
def load(p):
 s=gemmi.read_structure(str(RAW/f'{p}.cif'));s.setup_entities();return s[0]
def ca(p,ch):
 m=load(p);return {int(r.seqid.num):np.array([a.pos.x,a.pos.y,a.pos.z]) for r in m[ch] if r.entity_type.name=='Polymer' for a in r if a.name=='CA' and a.altloc in ['\x00',' ','A']}
def compare(a,b,ch='A'):
 x=ca(a,ch);y=ca(b,ch);sites=sorted(set(x)&set(y));p1=[gemmi.Position(*x[n]) for n in sites];p2=[gemmi.Position(*y[n]) for n in sites];sup=gemmi.superpose_positions(p1,p2);dist=[(sup.transform.apply(p2[i])-p1[i]).length() for i in range(len(sites))]
 print('CA_RMSD',a,b,ch,'n',len(sites),'rmsd',sup.rmsd,'max',max(dist),'position',sites[np.argmax(dist)])
 row={'position':sites,'coordinates':dist,'pdb_a':a,'pdb_b':b};return row
for aq in [('3S5Y','3TV8'),('3GXN','3HG2'),('3S5Y','3HG2'),('3S5Y','3GXT'),('3S5Y','3S5Z')]:
 result=compare(*aq);df=pd.DataFrame(result);df.to_csv(DER/f'compare_{aq[0]}_{aq[1]}.csv',index=False)
# Compare same-chain polar networks direct to independently modeled other DGJ.
for p in ['3S5Y','3TV8','4DO5']:
 m=load(p);out=[]
 for ch in m:
  for r in ch:
   if r.name!='DGJ':continue
   for la in r:
    if la.element.name not in ['O','N']:continue
    for pr in m[ch.name]:
     if pr.entity_type.name!='Polymer':continue
     for pa in pr:
      if pa.element.name in ['O','N'] and pa.name not in ['N','O']:
       # above excludes backbone N deliberately only sidechain bbox safely avoid H geometry,
       if la.pos.dist(pa.pos)<=3.5:out.append({'pdb':p,'ligand':r.name+'_'+ch.name,'lig_atom':la.name,'residue':pr.name,'position':pr.seqid.num,'atom':pa.name,'dist':round(la.pos.dist(pa.pos),3)})
 print(p,'Polar sidechain records',out,flush=True)
 pd.DataFrame(out).to_csv(DER/f'{p}_samechain_sidechain_polar_DGJ.csv',index=False)
# SASA protein-only relative ShrakeRupley monomer in previous context ASU uses crystal contact; redo isolated A subunit each retained.
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB import ShrakeRupley,Structure,Model,Chain
sp=MMCIFParser(QUIET=True).get_structure('bounded',RAW/'3S5Y.cif');allr=sp[0]['A'];model=Structure.Structure('mono');mm=Model.Model(0);cc=Chain.Chain('A')
for r in allr:
 if r.id[0]==' ':
  import copy;cl=copy.deepcopy(r);cc.add(cl)
mm.add(cc);model.add(mm)
Shr = ShrakeRupley();Shr.compute(model,level='R')
maxASA={'ALA':106,'ARG':248,'ASN':157,'ASP':163,'CYS':135,'GLN':198,'GLU':194,'GLY':85,'HIS':184,'ILE':169,'LEU':183,'LYS':205,'MET':188,'PHE':224,'PRO':151,'SER':140,'THR':172,'TRP':258,'TYR':229,'VAL':162}
variants=pd.read_csv(DER/'ClinVar_GLA_missense_all.tsv',sep='\t');plp=variants[variants.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])]
out=[]
for p in range(32,430):
 rs=[r for r in model[0]['A'] if r.id[1]==p]
 if not rs:continue
 r=rs[0]
 out.append({'position':p,'residue':r.resname,'monomer_ASA':r.sasa,'relative_ASA':r.sasa/maxASA[r.resname],'PLP_n':len(plp[plp.pos==p])})
out=pd.DataFrame(out);out.to_csv(DER/'GLA_pathogenic_site_monomerSASA.tsv',sep='\t',index=False)
print('MONOMER SASA categories',pd.cut(out.relative_ASA,[-1,.2,.5,2]).value_counts().to_dict(),flush=True)
print('P/LP site burden exposure',out[out.PLP_n>0].groupby(pd.cut(out.relative_ASA,[-1,.2,.5,2])).size().to_dict(),flush=True)
# Dens map3tv8 independent deposit for convergence, residues labels no whitening
# PDB mm bind comparison plot instance not claim dynamic ensemble delivery stoichiometry.
