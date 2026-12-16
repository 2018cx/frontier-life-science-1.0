import gemmi as g,numpy as np,json,gzip,xml.etree.ElementTree as ET
from scipy.spatial.distance import cdist
from rdkit import Chem
p=json.load(open('bay'))['PropertyTable']['Properties'][0];key=Chem.MolToInchiKey(Chem.MolFromSmiles(p['ConnectivitySMILES']));print(p,key);assert key in open('cvq').read()
s=g.read_pdb('6F7B');c=s[0]['A'];l=next(r for r in c if r.name=='CVQ');xyz=lambda a:np.array([list(x.pos) for x in a if not x.is_hydrogen()]);L=xyz(l)
seq=json.load(open('uni'))['sequence']['value'];ca=lambda c:{r.seqid.num:list(r.get_ca().pos) for r in c if r.get_ca() and r.seqid.num>=787};print('CA',len(ca(c)), 'mismatches',[(r.name,r.seqid.num) for r in c if r.get_ca() and r.seqid.num>=787 and g.find_tabulated_residue(r.name).one_letter_code.upper()!=seq[r.seqid.num-1]])
for r in c:
 if not r.get_ca():continue
 d=cdist(xyz(r),L);i,j=np.unravel_index(d.argmin(),d.shape)
 if d.min()<4: print(r,r[i].name,l[j].name,round(d.min(),2))
other=g.read_pdb('5DMZ');other.merge_chain_parts()
for a in other[0]:
 if a.name not in 'AB':continue
 ids=sorted(ca(a).keys() & ca(c).keys());x,y=[np.array([ca(q)[i] for i in ids]) for q in [a,c]];u,_,v=np.linalg.svd((x-x.mean(0)).T@(y-y.mean(0)));fit=lambda z:(z-x.mean(0))@u@v+y.mean(0);adp=next(r for r in a if r.name=='ADP');d=cdist(fit(xyz(adp)),L).min(1);print(a.name,len(ids),'RMSD',np.sqrt(((fit(x)-y)**2).sum(1).mean()),'ADP <2A',sum(d<2),len(d),d.min())
print(ET.parse(gzip.open('val')).find('.//*[@resname="CVQ"]').attrib)
b=g.as_refln_blocks(g.cif.read_file('sf'))[0];h=b.make_miller_array();fo=b.make_float_array('F_meas_au');ds=b.make_d_array();keep=np.isfinite(fo)&(ds<6)&(ds>=1.99);h=h[keep];fo=fo[keep];ds=ds[keep];print('reflections',len(h))
for omit in [True,False]:
 t=s.clone();ch=t[0]['A'];
 if omit:del ch[next(i for i,r in enumerate(ch) if r.name=='CVQ')]
 dc=g.DensityCalculatorX();dc.d_min=2;dc.rate=2;dc.set_grid_cell_and_spacegroup(t);dc.put_model_density_on_grid(t[0]);fc=g.transform_map_to_f_phi(dc.grid).get_value_by_hkl(h)
 for ix in np.array_split(np.argsort(ds),30):fc[ix]*=np.dot(fo[ix],abs(fc[ix]))/np.sum(abs(fc[ix])**2)
 diff=(fo-abs(fc))*np.exp(1j*np.angle(fc));grid=g.ComplexAsuData(s.cell,s.find_spacegroup(),h,diff.astype('complex64')).transform_f_phi_to_map(sample_rate=4);grid.normalize();z=np.array([grid.interpolate_value(a.pos) for a in l]);print('omit',omit,'R',sum(abs(fo-abs(fc)))/sum(fo),'median z',np.median(z),'z>3',sum(z>3),'range',min(z),max(z))
