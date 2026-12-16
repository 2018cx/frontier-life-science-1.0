import gemmi,numpy as np
from Bio import Align,SeqIO
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from statistics import mean,median
P='/app/data/raw/'
al=Align.PairwiseAligner();al.open_gap_score=-8;al.extend_gap_score=-0.5
bov,hum=(str(SeqIO.read(P+f,'fasta').seq) for f in ['bovfasta','unifasta']);a=al.align(bov,hum)[0]; mp={i+1:j+1 for i,j in zip(*a.indices) if min(i,j)>=0}; print('UniProt alignment identities',a.counts().identities,'aligned',len(mp),'lengths',len(bov),len(hum))
ref=gemmi.read_structure(P+'2e1q',format=gemmi.CoorFormat.Mmcif); hpoly={r.seqid.num:r.name for r in ref[0]['A'] if r.entity_type==gemmi.EntityType.Polymer}
for f in ['pc_all','pc_oxy']:
 m=next(Chem.SDMolSupplier(P+f));print('PubChem',m.GetProp('_Name'),rdMolDescriptors.CalcMolFormula(m),Chem.MolToInchiKey(m))
ccd=gemmi.cif.read_file(P+'ccd141').sole_block(); print('CCD141 formula',ccd.find_value('_chem_comp.formula'),'IUPAC InChIKey',[(str(r[0]),str(r[1])) for r in ccd.find('_pdbx_chem_comp_descriptor.',['type','descriptor']) if r[0]=='InChIKey']);print('human cofactor metals',[(c.name,r.name,a.name) for c in ref[0] for r in c for a in r if a.element.name=='Mo'])

def omit_map(s,refl,lig):
 # Ligand-omitted phases and simple shell-wise bulk scale. Other atoms held fixed.
 omitted=s.clone()
 for c in omitted[0]:
  for i in reversed(range(len(c))):
   if c[i].name==lig: del c[i]
 dd=gemmi.DensityCalculatorX();dd.d_min=1.9;dd.rate=2.3;dd.set_grid_cell_and_spacegroup(omitted);dd.put_model_density_on_grid(omitted[0]);
 h=refl.make_miller_array(); f=refl.make_float_array('F_meas_au'); status=np.array(list(refl.block.find_values('_refln.status'))); ok=np.isfinite(f)&(f>0)&np.isin(status,['o','f']);h=h[ok];f=f[ok];status=status[ok];
 fc=gemmi.transform_map_to_f_phi(dd.grid,half_l=True).get_value_by_hkl(h); amp=np.abs(fc); d=refl.make_1_d2_array()[ok]; ratio=np.empty_like(f)
 for ix in np.array_split(np.argsort(d),30):
  fit=ix[status[ix]=='o'];ratio[ix]=np.dot(amp[fit],f[fit])/np.dot(amp[fit],amp[fit]);
 diff=f-ratio*amp; phase=fc/np.maximum(amp,1e-20); grid=gemmi.ComplexAsuData(s.cell,gemmi.find_spacegroup_by_name(s.spacegroup_hm),h,(diff*phase).astype('complex64')).transform_f_phi_to_map(sample_rate=3);grid.normalize(); print('omit reflections',len(h),'minimum d',1/np.sqrt(max(d)),'amplitude residual work/free',*[round(float(np.sum(np.abs(diff[status==v]))/np.sum(f[status==v])),3) for v in ['o','f']]);return grid
for k,fn,lig,sf in [('3bdj','pdb','141','pdb_sf'),('8j79','8j79','141','8j79_sf'),('3nrz','3nrz','HPA',None),('3amz','3amz','URC',None)]:
 cif=gemmi.cif.read_file(P+fn).sole_block(); s=gemmi.make_structure_from_block(cif); print('\n',k,cif.find_value('_diffrn_radiation.pdbx_diffrn_protocol'),s.resolution,cif.find_value('_entity_src_nat.pdbx_organism_scientific'))
 def readmap(suffix):
  m=gemmi.read_ccp4_map(P+k+suffix,setup=True).grid;m.normalize();return m
 d=readmap('.ccp4'); df=readmap('_diff.ccp4');om=omit_map(s,gemmi.as_refln_blocks(gemmi.cif.read_file(P+sf))[0],lig) if sf else None
 metals=[(c.name,r,a) for c in s[0] for r in c for a in r if a.element.name=='Mo']; poly=[(c.name,r) for c in s[0] for r in c if r.entity_type==gemmi.EntityType.Polymer]
 for c in s[0]:
  for r in c:
   if r.name!=lig: continue
   for alt in sorted(set(a.altloc for a in r)):
    atoms=[a for a in r if a.altloc==alt and not a.element.is_hydrogen]; dist,a,mo,mc,co=min(((a.pos.dist(mo.pos),a,mo,mc,co) for a in atoms for mc,co,mo in metals),key=lambda x:x[0]); print('ligand',c.name,str(r.seqid),repr(alt),'n',len(atoms),'occupancy',round(atoms[0].occ,2),'closest Mo',mc,co.name,a.name,a.element.name,round(dist,3),'Mo contacts <3A',[(a.name,round(a.pos.dist(mo.pos),2)) for a in atoms if a.pos.dist(mo.pos)<3]);
    for nm,g in [('deposited 2Fo-Fc',d),('deposited difference',df),('ligand-omit Fo-Fc',om)]:
     if g is None:continue
     z=[g.interpolate_value(a.pos) for a in atoms]; print(nm,'min/median/max',*[round(x,2) for x in (min(z),median(z),max(z))],'n > 3σ',sum(x>3 for x in z),'nearest-atom σ',round(g.interpolate_value(a.pos),2));
    print('contacts',[(cr,str(rr.seqid),rr.name,mp.get(rr.seqid.num),hpoly.get(mp.get(rr.seqid.num))) for cr,rr in poly if any(at.pos.dist(la.pos)<3.6 for at in rr if not at.element.is_hydrogen for la in atoms)])
ccd=gemmi.cif.read_file(P+'ccdtei').sole_block();m=next(Chem.SDMolSupplier(P+'pc_feb'));print('Febuxostat CID and key',m.GetProp('_Name'),Chem.MolToInchiKey(m),'1N5X TEI key',[(r[0],r[1]) for r in ccd.find('_pdbx_chem_comp_descriptor.',['type','descriptor']) if r[0]=='InChIKey']);
s=gemmi.read_structure(P+'1n5x.cif');
for c in s[0]:
 for r in c:
  if r.name=='TEI': print('1N5X',c.name,'febuxostat nearest Mo',min((a.pos.dist(m.pos),a.name) for a in r for rr in c for m in rr if m.element.name=='Mo'))
