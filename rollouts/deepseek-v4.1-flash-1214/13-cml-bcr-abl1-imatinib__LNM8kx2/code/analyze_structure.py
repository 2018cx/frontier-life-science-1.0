import gemmi, numpy as np, math, json, os
from scipy.spatial.transform import Rotation

RES_INFO={'1IEP':('A','201'),'1OPJ':('A','3'),'2HYY':('A','600'),'2HYY_C':('C','600')}

def chain(st,name):
    return next(c for c in st[0] if c.name==name)
def residue_by_num(st,ch,num):
    return next(r for r in chain(st,ch) if r.seqid.num==num and r.name not in ('HOH','STI','CL','MYR'))
def ligand(st,ch,num):
    return next(r for r in chain(st,ch) if r.seqid.num==num and r.name=='STI')
def atom(res,name):
    return next((a for a in res if a.name==name),None)

def ca_dict(st,ch):
    out={}
    for r in chain(st,ch):
        a=atom(r,'CA')
        if a and 235<=r.seqid.num<=490: out[r.seqid.num]=np.array([a.pos.x,a.pos.y,a.pos.z])
    return out

def dih(ps):
    p0,p1,p2,p3=ps
    b0=p0-p1; b1=p2-p1; b2=p3-p2; b1=b1/np.linalg.norm(b1)
    v=b0-np.dot(b0,b1)*b1; w=b2-np.dot(b2,b1)*b1
    return math.degrees(math.atan2(np.dot(np.cross(b1,v),w),np.dot(v,w)))

def conf_metrics(st,ch,offset=0):
    mx=lambda r1,ns,r2,ms:min([atom(r1,n).pos.dist(atom(r2,m).pos) for n in ns for m in ms if atom(r1,n) and atom(r2,m)],default=float('nan'))
    k271,e286=residue_by_num(st,ch,271+offset),residue_by_num(st,ch,286+offset)
    d381,f382,g383=residue_by_num(st,ch,381+offset),residue_by_num(st,ch,382+offset),residue_by_num(st,ch,383+offset)
    P=lambda r,a:np.array(list(atom(r,a).pos))
    phi=dih([P(d381,'C'),P(f382,'N'),P(f382,'CA'),P(f382,'C')])
    psi=dih([P(f382,'N'),P(f382,'CA'),P(f382,'C'),P(g383,'N')])
    return {'lys271_nz_to_glu286_oe_min_A':mx(k271,['NZ'],e286,['OE1','OE2']),
            'asp381_od_to_lys271_nz_min_A':mx(d381,['OD1','OD2'],k271,['NZ']),
            'phe382_phi_deg':phi,'phe382_psi_deg':psi,'glu286_ca_to_phe382_ca_A':np.linalg.norm(P(e286,'CA')-P(f382,'CA'))}

def contacts(st,ch,lig):
    cc=[]
    for la in lig:
        if la.is_hydrogen(): continue
        for pc in st[0]:
            for pr in pc:
                if pr.entity_type!=gemmi.EntityType.Polymer: continue
                for pa in pr:
                    if pa.is_hydrogen(): continue
                    d=la.pos.dist(pa.pos)
                    if d<=4.0: cc.append({'d_A':d,'lig_atom':la.name,'lig_element':la.element.name,'chain':pc.name,'resname':pr.name,'resnum':pr.seqid.num,'protein_atom':pa.name,'protein_element':pa.element.name})
    pol=[x for x in cc if x['lig_element'] in ('N','O') and x['protein_element'] in ('N','O') and x['d_A']<=3.4]
    return sorted(cc,key=lambda x:x['d_A']),sorted(pol,key=lambda x:x['d_A'])

def kabsch(mobile,fixed):
    mc=mobile.mean(0); fc=fixed.mean(0); X=mobile-mc; Y=fixed-fc
    U,S,Vt=np.linalg.svd(X.T@Y); d=np.sign(np.linalg.det(Vt.T@U.T)); D=np.diag([1,1,d]); R=Vt.T@D@U.T; t=fc-R@mc
    fit=(R@mobile.T).T+t
    return R,t,float(np.sqrt(np.mean(np.sum((fit-fixed)**2,axis=1))))

def lig_heavy(res): return {a.name:np.array([a.pos.x,a.pos.y,a.pos.z]) for a in res if not a.is_hydrogen()}

def compare_pose(s1,c1,l1,s2,c2,l2,offset2=0):
    a,b=ca_dict(s1,c1),ca_dict(s2,c2); core=[n for n in sorted(a.keys()) if n+offset2 in b and (260<=n<=279 or 311<=n<=375 or 411<=n<=480)]
    R,t,rms=kabsch(np.array([b[n+offset2] for n in core]),np.array([a[n] for n in core]))
    l1h,l2h=lig_heavy(l1),lig_heavy(l2); common=sorted(set(l1h)&set(l2h)); mov=np.array([l2h[n] for n in common]); mov=(R@mov.T).T+t; fix=np.array([l1h[n] for n in common])
    return {'core_CA_n':len(core),'core_CA_RMSD_A':rms,'ligand_common_heavy_n':len(common),'ligand_RMSD_A':float(np.sqrt(np.mean(np.sum((mov-fix)**2,axis=1))))}

def load_map_coeff(path):
    b=gemmi.cif.read(path).sole_block()
    def fv(label,typ=float,missing=np.nan):
        out=[]
        for x in b.find_values(label): out.append(missing if x in ('?','.') else typ(x))
        return np.asarray(out)
    # validation map coefs use FWT/PHWT
    hkl=np.column_stack([fv('_refln.index_h'),fv('_refln.index_k'),fv('_refln.index_l')])
    F=fv('_refln.pdbx_FWT'); P=fv('_refln.pdbx_PHWT'); mask=np.isfinite(F)&np.isfinite(P)
    vals=[float(b.find_value('_cell.'+x)) for x in ['length_a','length_b','length_c','angle_alpha','angle_beta','angle_gamma']]
    m=gemmi.Mtz(); m.cell=gemmi.UnitCell(*vals); sg=b.find_value('_symmetry.space_group_name_H-M').strip("'"); m.spacegroup=gemmi.find_spacegroup_by_name(sg)
    ds=m.add_dataset('map').id
    for x in 'HKL': m.add_column(x,x,ds,expand_data=False)
    m.set_data(hkl[mask].astype(np.float32)); m.add_column('FWT','F',ds); m.add_column('PHWT','P',ds); m.array[:,3]=F[mask]; m.array[:,4]=P[mask]
    return m

def rscc(st,lig,map_path,d_min):
    m=load_map_coeff(map_path); obs=m.transform_f_phi_to_map('FWT','PHWT',sample_rate=3)
    calc=gemmi.DensityCalculatorX(); calc.d_min=d_min; calc.set_grid_cell_and_spacegroup(st); calc.initialize_grid(); calc.put_model_density_on_grid(st[0]); cmap=calc.grid
    # sample atom centres plus 0.6 and 1.0 A offsets on a deterministic spherical grid
    sph=[]
    phi=(1+5**0.5)/2
    for i in range(12):
        z=1-2*(i+0.5)/12; r=(1-z*z)**0.5; th=2*math.pi*i/phi; sph.append(np.array([r*math.cos(th),r*math.sin(th),z]))
    center=[]; around=[]
    for a in lig:
        if a.is_hydrogen(): continue
        p=np.array([a.pos.x,a.pos.y,a.pos.z]); center.append((obs.interpolate_value(a.pos),cmap.interpolate_value(a.pos)))
        for u in sph:
            for rad in (0.6,1.0):
                q=gemmi.Position(*(p+rad*u)); around.append((obs.interpolate_value(q),cmap.interpolate_value(q)))
    def corr(x):
        x=np.array(x); return float(np.corrcoef(x[:,0],x[:,1])[0,1])
    return {'all_points':corr(center+around),'atom_centers':corr(center),'n_points':len(center+around),'n_atoms':len(center),'obs_spacing_A':list(obs.spacing),'calc_spacing_A':list(cmap.spacing)}

def main():
    info={}
    structs={p:gemmi.read_structure(p+'.cif') for p in ['1IEP','1OPJ','2HYY','1M52','2G2I']}
    # conformation metrics
    conf={}
    for p,ch in [('1IEP','A'),('1IEP','B'),('1OPJ','A'),('2HYY','A'),('1M52','A'),('2G2I','A')]:
        conf[p+':'+ch]=conf_metrics(structs[p],ch,19 if p=='1OPJ' else 0)
    info['conformation']=conf
    # contacts and density for ligand-bearing structures
    info['ligands']={}
    for k,(ch,num) in RES_INFO.items():
        p=k.split('_')[0]; st=structs[p]; lig=ligand(st,ch,int(num)); cc,pol=contacts(st,ch,lig)
        info['ligands'][k]={'contacts':cc,'polar_contacts':pol,'ligand_atom_count_heavy':len([a for a in lig if not a.is_hydrogen()])}
    for p,mp,d in [('1IEP','1iep_validation_2fo-fc_map_coef.cif',2.10),('1OPJ','1OPJ_2fo.cif',1.75),('2HYY','2HYY_2fo.cif',2.40)]:
        ch,num=RES_INFO[p]; st=structs[p]; info['ligands'][p]['density']=rscc(st,ligand(st,ch,int(num)),mp,d)
    # paired pose comparisons
    pairs=[('1IEP_A_B','1IEP','A',201,'1IEP','B',202),('1IEP_1OPJ','1IEP','A',201,'1OPJ','A',3),('1IEP_2HYY','1IEP','A',201,'2HYY','A',600),('1OPJ_2HYY','2HYY','A',600,'1OPJ','A',3),('2HYY_A_C','2HYY','A',600,'2HYY','C',600)]
    info['pose_comparison']={}
    for label,p1,c1,n1,p2,c2,n2 in pairs:
        info['pose_comparison'][label]=compare_pose(structs[p1],c1,ligand(structs[p1],c1,n1),structs[p2],c2,ligand(structs[p2],c2,n2),19 if p2=='1OPJ' else 0)
    json.dump(info,open('structure_results.json','w'),indent=2)
    print(json.dumps(info,indent=2))

if __name__=='__main__':main()
