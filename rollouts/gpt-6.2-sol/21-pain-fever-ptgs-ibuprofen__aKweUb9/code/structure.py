from pathlib import Path
import gzip, xml.etree.ElementTree as ET
import gemmi as g
import numpy as np
from scipy.spatial.distance import cdist
from scipy.optimize import least_squares
from Bio.Align import PairwiseAligner
R=Path('/app/data/raw')
A=PairwiseAligner(); A.match_score=2; A.mismatch_score=-1; A.open_gap_score=-12; A.extend_gap_score=-.4

def xyz(a):return [a.pos.x,a.pos.y,a.pos.z]
def atomset(r):return [a for a in r if not a.element.is_hydrogen and a.altloc in ('\0','A')]
def residues(st,c):return {r.seqid.num:r for ch in st[0] if ch.name==c for r in ch if r.entity_type==g.EntityType.Polymer}
def ligands(st,name):return [(c.name,r) for c in st[0] for r in c if r.name==name]
def seq(r):return ''.join(g.find_tabulated_residue(x.name).one_letter_code for x in r.values())
def read(n):return g.read_structure(str(R/(n+'.cif')),merge_chain_parts=True)

def map_of(st,n,reso):
    # Scale ligand-omitted model amplitudes against observations on working set;
    # use model phases and an unweighted Fo-Fc Fourier difference. No refinement.
    omit=st.clone(); removed=0
    for ch in omit[0]:
        for i in reversed(range(len(ch))):
            if ch[i].name=='IBP':del ch[i]; removed+=1
    rb=g.as_refln_blocks(g.cif.read(str(R/f'sf{n}.cif')))[0]
    h=rb.make_miller_array(); res=rb.make_1_d2_array(); obs=rb.make_float_array('F_meas_au' if n==1 else 'intensity_meas');
    statuses=np.array([str(r[0]) for r in rb.block.find(['_refln.status'])]); assert len(statuses)==len(h)
    keep=np.isfinite(obs)&np.isin(statuses,['o','f'])&(res<=1/(reso-.025)**2)
    h,res,obs,statuses=h[keep],res[keep],obs[keep],statuses[keep]
    if n==2: obs=np.sqrt(obs.clip(min=0))
    dc=g.DensityCalculatorX();dc.d_min=reso;dc.rate=2.0;dc.set_grid_cell_and_spacegroup(omit);dc.put_model_density_on_grid(omit[0]);
    fc=g.transform_map_to_f_phi(dc.grid).get_value_by_hkl(h)
    def model(p):return np.exp(p[0]+p[1]*res)*np.abs(fc)
    fit=least_squares(lambda p:(model(p)-obs)[statuses=='o'],[0,0]); diff=obs-model(fit.x)
    print('Difference-map',n,'removed',removed,'working/free counts',sum(statuses=='o'),sum(statuses=='f'),'r_work,free',*[round(np.abs(diff[statuses==k]).sum()/obs[statuses==k].sum(),4) for k in ('o','f')]);
    mtz=g.Mtz(with_base=True);mtz.spacegroup=st.find_spacegroup(); mtz.set_cell_for_all(st.cell);mtz.add_dataset('observed_minus_omit');mtz.add_column('DF','F');mtz.add_column('PHI','P');mtz.set_data(np.column_stack((h,diff,np.angle(fc,deg=True))).astype('float32'))
    grid=mtz.transform_f_phi_to_map('DF','PHI',sample_rate=3); grid.normalize();return grid

def fit_and_overlap(st,c,lig,other,ref_chain,acid):
    r=residues(st,c); rr=residues(other,ref_chain); keys=tuple(r); refs=tuple(rr)
    al=A.align(seq(r),seq(rr))[0]; pairs=[(keys[i],refs[j]) for i,j in zip(*al.indices) if i>=0 and j>=0 and r[keys[i]].find_atom('CA','*') and rr[refs[j]].find_atom('CA','*')]
    lig_xyz=np.array([xyz(a) for a in atomset(lig)]); ref_xyz=np.array([xyz(a) for a in atomset(acid)])
    v=np.array([xyz(r[i].find_atom('CA','*')) for i,j in pairs]); w=np.array([xyz(rr[j].find_atom('CA','*')) for i,j in pairs]);
    keep=cdist(v,lig_xyz).min(axis=1)<12; v=v[keep];w=w[keep]
    vc=v.mean(0);wc=w.mean(0);u,d,vt=np.linalg.svd((w-wc).T@(v-vc)); q=np.eye(3);q[2,2]=np.linalg.det(u@vt); rot=u@q@vt
    moved=(ref_xyz-wc)@rot+vc; distance=cdist(lig_xyz,moved).min(axis=1)
    print('  substrate',other.name,ref_chain,'nCA',sum(keep),'Cα RMSD',round(np.sqrt(np.mean(np.sum(((w-wc)@rot+vc-v)**2,axis=1))),2),'ibuprofen atoms <2 Å',sum(distance<2),'/',len(distance),'closest',round(distance.min(),2))

for n,pdb,refs in [(1,'1EQG',['1DIY']),(2,'4PH9',['1CVU','3HS5'])]:
    st=read('pdb'+str(n)); b=g.cif.read(str(R/(f'pdb{n}.cif'))).sole_block(); root=ET.parse(gzip.open(R/f'val{n}.xml.gz'))
    reso=float(b.find_value('_refine.ls_d_res_high')); print(pdb,'species',b.find_value('_entity_src_nat.pdbx_organism_scientific') or b.find_value('_entity_src_gen.pdbx_gene_src_scientific_name'),'resolution',reso,'Rfree',b.find_value('_refine.ls_R_factor_R_free'))
    grid=map_of(st,n,reso)
    hs=''.join((R/f'PTGS{n}-human.fasta').read_text().splitlines()[1:]);
    for c,lig in ligands(st,'IBP'):
        lig_atoms=atomset(lig); r=residues(st,c); lxi=np.array([xyz(a) for a in lig_atoms]); pa=[(k,rr.name,a) for k,rr in r.items() for a in atomset(rr)]; dd=cdist(np.array([xyz(a) for _,_,a in pa]),lxi);
        near=sorted({(k,name) for (k,name,_),d in zip(pa,dd.min(axis=1)) if d<4});
        al=A.align(seq(r),hs)[0]; keys=tuple(r); mapping={keys[i]:(j+1,hs[j],seq(r)[i]) for i,j in zip(*al.indices) if i>=0 and j>=0}; print(' chain',c,'lig',lig.seqid,'contact human correspondence',[(k,name,mapping.get(k)) for k,name in near]);
        pol=[]
        for i,(k,rr,a) in enumerate(pa):
            if a.element.name not in ('N','O'):continue
            for j,la in enumerate(lig_atoms):
                if la.element.name=='O' and dd[i,j]<3.5:pol.append((k,rr,a.name,la.name,round(dd[i,j],2)))
        v=[x.attrib for x in root.iter('ModelledSubgroup') if x.attrib.get('resname')=='IBP' and x.attrib.get('chain')==c];
        z=np.array([grid.interpolate_value(a.pos) for a in lig_atoms]);
        # Negative spatial reference at resolved pocket atoms omitted only for IBP.
        mask=np.array([k in [x[0] for x in near] for k,_,_ in pa]); zref=np.array([grid.interpolate_value(a.pos) for mt,(_,_,a) in zip(mask,pa) if mt]);
        print('  polar',pol,'wwPDB RSCC/RSR',[(i.get('rscc'),i.get('rsr')) for i in v], 'difference z ligand min/median/max',np.round(np.percentile(z,[0,50,100]),2),'>3',sum(z>3),'/',len(z),'retained pocket atom z median',round(np.median(zref),2));
        for j in refs:
            other=read(j);
            for ch,acid in ligands(other,'ACD'):
                fit_and_overlap(st,c,lig,other,ch,acid)
