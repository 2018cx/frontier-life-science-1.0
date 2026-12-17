"""Inventory, drug identity, sequence and contact audit; rigid transfers, not affinity estimates."""
from coords import *
import pandas as pd, json
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices
from rdkit import rdBase
from scipy.spatial.distance import cdist
from rdkit.Chem import rdFMCS
from itertools import product

def write(name,t):pd.DataFrame(t).to_csv(out/(name+'.tsv'),sep='\t',float_format='%.7f',index=False)

def inventory():
    found={k:{e['identifier'] for e in json.loads((raw/(k+'_entries.json')).read_text())['result_set']} for k in ['72Q','Q99814']}
    print('RCSB result count', {k:len(v) for k,v in found.items()},'intersection',found['72Q']&found['Q99814'])
    print('PDBe component index',json.loads((raw/'72Q_inpdb.json').read_text()))
    tab=[]
    for id in sorted(set.union(*found.values(),{'5T0T'})):
        b=cif(id.lower()); chem={r[0]:text(r[1]) for r in b.find('_chem_comp.',['id','formula'])}
        lig=sorted({r[0] for r in b.find('_pdbx_nonpoly_scheme.',['mon_id']) if r[0]!='HOH'})
        ref=';'.join(r[0]+':'+r[1]+' '+r[2]+'-'+r[3] for r in b.find('_struct_ref_seq.',['pdbx_strand_id','pdbx_db_accession','db_align_beg','db_align_end']) if r[1] in ['Q99814','P97481'])
        refkeys=[x for x in b.find_values('_struct_ref.pdbx_db_accession') if x in ['Q99814','P97481']]
        code=b.find_value('_pdbx_database_status.status_code')
        tab.append(dict(pdb=id,status=code,EPAS1=ref or ','.join(refkeys),nonwater=';'.join(c+':'+chem[c] for c in lig),
                        same_formula=','.join(c for c in lig if chem[c]=='C17 H12 F3 N O4 S'),ccd72Q='72Q' in lig))
        if id in ['5T0T','5UFP']:print(id,code,[list(r) for r in b.find('_pdbx_database_PDB_obs_spr.',['date','id','pdb_id','replace_pdb_id'])])
    write('inventory',tab);print('same formula entries', [r for r in tab if r['same_formula']]);print('72Q CCD model source',cif('72Q').find_value('_chem_comp.pdbx_model_coordinates_db_code'))
    print('status',json.loads((raw/'5t0t_status.json').read_text())['rcsb_repository_holdings_combined'])

def chemical_check():
    print('Gemmi',gemmi.__version__,'RDKit',rdBase.rdkitVersion)
    t=[]
    for p,(ch,comp) in pairs.items():
        if comp is None:continue
        c=cif(comp); cryst=ligand(p);mol=ccd_mol(comp,cryst); ideal=ccd_mol(comp)
        key=next(r[1] for r in c.find('_pdbx_chem_comp_descriptor.',['type','descriptor']) if r[0]=='InChIKey')
        assert key==Chem.MolToInchiKey(mol)==Chem.MolToInchiKey(ideal)
        bonds=[a.GetNeighbors()[0].GetProp('name') for a in mol.GetAtoms() if a.GetSymbol()=='F']
        chirality=[(mol.GetAtomWithIdx(i).GetProp('name'),tag) for i,tag in Chem.FindMolChiralCenters(mol)]
        coords=mol.GetConformer().GetPositions();dist=cdist(coords,coords)
        assert all((dist[i,j]<1.9)==(mol.GetBondBetweenAtoms(i,j) is not None) for i in range(len(dist)) for j in range(i))
        d=dict(PDB=p,CCD=comp,synonym=text(c.find_value('_chem_comp.pdbx_synonyms')),name=text(c.find_value('_chem_comp.name')),formula=rdMolDescriptors.CalcMolFormula(mol),crystal_InChIKey=key,centers=chirality,F_attached_to=bonds,heavy=len(cryst),SMILES=Chem.MolToSmiles(mol));t.append(d);print(d)
    write('chemical',t)
seq={a:str(SeqIO.read(raw/(a+'.fasta'),'fasta').seq) for a in ('P97481','Q99814')}

def seqcheck():
    m,h=[seq[k] for k in ['P97481','Q99814']]
    aligner=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-.5)
    alignment=aligner.align(m,h)[0];(out/'sequence_alignment.txt').write_text(str(alignment))
    mapping={i+1:j+1 for i,j in zip(*alignment.indices) if min(i,j)>=0}
    t=[]
    for i in range(239,351):
        assert mapping[i]==i
        t.append(dict(mouse_pos=i,mouse=m[i-1],human_pos=mapping[i],human=h[mapping[i]-1]))
    write('sequence_map',t)
    print('full canonical lengths mouse/human',len(m),len(h));print('239-350 aligned',len(t),'identical',sum(x['mouse']==x['human'] for x in t),'changes',[x for x in t if x['mouse']!=x['human']]);rows=[]
    for p,(ch,comp) in pairs.items():
        b=cif(p);entity=next(i for i,s in b.find('_entity_poly.',['entity_id','pdbx_strand_id']) if s==ch)
        org=next(text(name) for i,name in b.find('_entity_src_gen.',['entity_id','pdbx_gene_src_scientific_name']) if i==entity)
        construct=next(''.join(text(s).split()) for i,s in b.find('_entity_poly.',['entity_id','pdbx_seq_one_letter_code_can']) if i==entity)
        ref=next(r for r in b.find('_struct_ref_seq.',['pdbx_strand_id','pdbx_db_accession','seq_align_beg','seq_align_end','db_align_beg','db_align_end','pdbx_auth_seq_align_beg','pdbx_auth_seq_align_end']) if r[0]==ch)
        acc=ref[1];s,e,i,j,u,v=map(int,list(ref)[2:]);assert (i,j)==(u,v) and j-i==e-s
        diffs=[seq[acc][k-1]+str(k)+construct[k-i+s-1] for k in range(i,j+1) if seq[acc][k-1]!=construct[k-i+s-1]]
        d=domain(p); assert all(aa(r)==construct[k-i+s-1] for k,r in d.items())
        missing=sorted(set(range(239,351))-set(d)); method=text(b.find_value('_exptl.method'))
        info=dict(pdb=p,auth_chain=ch,organism=org,acc=acc,ref_range=f'{i}-{j}',mutations=','.join(diffs),observed_239_350=len(d),missing_in_window=missing,method=method,
            resolution=text(b.find_value('_em_3d_reconstruction.resolution')) or text(b.find_value('_refine.ls_d_res_high')),Rwork=text(b.find_value('_refine.ls_R_factor_R_work')),Rfree=text(b.find_value('_refine.ls_R_factor_R_free')),
            ligand=comp,partner=[list(r) for r in b.find('_struct_ref_seq.',['pdbx_strand_id','pdbx_db_accession']) if r[1] in ('P27540','P53762')],
            nonpoly=[list(r) for r in b.find('_pdbx_nonpoly_scheme.',['asym_id','pdb_strand_id','mon_id','pdb_seq_num']) if r[2]==comp]);print(info);rows.append(info)
    write('constructs',rows)

def contacts():
    details=[];summary=[];sets={}; quality=[]
    for p,(ch,comp) in pairs.items():
        if comp is None:continue
        lig=ligand(p);lp=xyz(lig);local=[];m=struct(p)[0]
        for chain in m:
            entries=[];n_pairs=0
            for r in chain:
                if r.het_flag!='A':continue
                ds=cdist(xyz(r),lp);i,j=np.unravel_index(ds.argmin(),ds.shape);d=ds[i,j];n_pairs+=np.count_nonzero(ds<=4)
                if d<=4:local.extend([a.b_iso for a in r]);
                k=r.seqid.num
                info=dict(pdb=p,auth_chain=chain.name,res=k,aa=aa(r),protein_atom=r[i].name,ligand=comp,ligand_atom=lig[j].name,distance=d,
                          atom_pairs_4A=(ds<=4).sum(),human_aa=(seq['Q99814'][k-1] if chain.name==ch and 239<=k<=350 else ''))
                details.append(info);entries.append(info)
            if not entries:continue
            best=min(entries,key=lambda r:r['distance']);rec=dict(pdb=p,auth_chain=chain.name,nearest=best['aa']+str(best['res'])+':'+best['protein_atom']+'-'+best['ligand_atom'],min_distance=best['distance'],pairs4=n_pairs)
            for cutoff in [3.5,4,4.5,5,6]:
                near={item['res'] for item in entries if item['distance']<=cutoff};rec['count'+str(cutoff)]=len(near)
                if chain.name==ch:
                    assert all(e['aa']==e['human_aa'] for e in entries if e['distance']<=cutoff)
                    sets[p,cutoff]=near
            print(rec);summary.append(rec)
        q=dict(pdb=p,occ_min=min(a.occ for a in lig),occ_max=max(a.occ for a in lig),lig_B=np.mean([a.b_iso for a in lig]),contact_res_B=np.mean(local),n_contact_atoms=len(local))
        quality.append(q);print(q)
    write('contacts',details);write('contact_summary',summary);write('B_factors',quality)
    print('7w80 by residue, special sites too')
    print(pd.DataFrame([r for r in details if r['pdb']=='7w80' and r['auth_chain']=='B' and (r['distance']<=5 or r['res'] in [247,262])]).round(4).to_string(index=False))
    overlap=[]
    for p in ['5tbm','5ufp']:
        for cutoff in [3.5,4,4.5,5,6]:
            x,y=sets['7w80',cutoff],sets[p,cutoff]
            row=dict(human=p,cutoff=cutoff,mouse=len(x),human_count=len(y),shared=len(x&y),union=len(x|y),jaccard=len(x&y)/len(x|y),mouse_only=sorted(x-y),human_only=sorted(y-x));overlap.append(row)
    print(pd.DataFrame(overlap).to_string(index=False));write('overlap',overlap)
    return sets

def pseudo_cb(r):
    n,ca,c=[pos(r[name][0]) for name in ['N','CA','C']]
    b=ca-n;d=c-ca
    return ca-.58273431*np.cross(b,d)+.56802827*b-.54067466*d

def substrate(p,lxyz):
    # Contact/clash diagnostics with fixed protein conformation. Includes no water.
    a=domain(p);atoms=[(i,r.name,x) for i,r in a.items() for x in r]; ds=cdist(xyz(x for i,n,x in atoms),lxyz)
    near=lambda k:{atoms[i][0] for i in np.flatnonzero(ds.min(1)<=k)}
    i,j=np.unravel_index(ds.argmin(),ds.shape);idx,name,atom=atoms[i]
    def d(k):return cdist(xyz(a[k]),lxyz).min()
    return dict(closest=f'{name}{idx}:{atom.name}',minimum=ds.min(),lt2=(ds<2).sum(),lt25=(ds<2.5).sum(),
        contacts4=len(near(4)),R247=d(247),M252=d(252),pos262=d(262),H293=d(293),G323=d(323),
        virtual_CB323=cdist(pseudo_cb(a[323])[None],lxyz).min(),virtual_CB305=cdist(pseudo_cb(a[305])[None],lxyz).min()),near

def transfer(sets):
    m='7w80';x=ligand(m);lp=xyz(x);rows=[];fitted=[]
    for p,(ch,comp) in pairs.items():
        n,rms,tx=fit(m,p);npoc,rms_p,txp=fit(m,p,sets[m,5]);ligxyz=tx(lp)
        stats,near=substrate(p,ligxyz); common=near(4)&sets[m,4]
        d=domain(p); errors=[np.linalg.norm(pseudo_cb(r)-pos(r['CB'][0])) for r in d.values() if 'CB' in r]
        row=dict(pdb=p,n=n,CA_rms=rms,n_pocket=npoc,CA_pocket_refit_rms=rms_p,global_fit_pocket_rms=np.sqrt(np.mean([np.sum((tx(pos(domain(m)[i]['CA'][0]))-pos(d[i]['CA'][0]))**2) for i in sets[m,5]])),
            centroid_shift_between_fits=np.linalg.norm(ligxyz.mean(0)-txp(lp).mean(0)),shared4=len(common),estimated_CB_mean_error=np.mean(errors),**stats)
        rows.append(row)
        if p in ['5tbm','5ufp']:
            # Both structures have the same non-F heavy scaffold. Optimize only equivalent atom assignments.
            scaffold=[]
            for k in [m,p]:
                mol=ccd_mol(pairs[k][1],ligand(k));mol=Chem.DeleteSubstructs(mol,Chem.MolFromSmarts('[#9]'));Chem.SanitizeMol(mol);Chem.RemoveStereochemistry(mol);scaffold.append(mol)
            mob,ref=scaffold; a=tx(mob.GetConformer().GetPositions());b=ref.GetConformer().GetPositions();matches=ref.GetSubstructMatches(mob,uniquify=False)
            assert len(a)==len(b) and matches
            best=min(np.sqrt(np.mean(np.sum((a-b[list(q)])**2,axis=1))) for q in matches)
            fitted.append(dict(pdb=p,scaffold_size=len(a),rmsd_no_ligand_fit=best,matches=len(matches),center_delta=np.linalg.norm(a.mean(0)-b.mean(0))))
    write('transfer',rows);write('scaffold',fitted)
    print(pd.DataFrame(rows).round(4).to_string(index=False));print(pd.DataFrame(fitted).round(4).to_string(index=False))
if __name__=='__main__':
    inventory();chemical_check();seqcheck();sets=contacts();transfer(sets)
