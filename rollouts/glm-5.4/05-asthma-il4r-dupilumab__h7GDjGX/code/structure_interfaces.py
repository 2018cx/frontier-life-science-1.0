import gemmi, numpy as np, pandas as pd, json, math
from pathlib import Path
AA3=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())
def atoms(pdb):
    b=gemmi.cif.read(f'/app/analysis/{pdb}.cif').sole_block()
    cols=['label_comp_id','auth_asym_id','auth_seq_id','label_atom_id','Cartn_x','Cartn_y','Cartn_z']
    out=[]
    for r in b.find('_atom_site.',cols):
        if r[0] in AA3:
            out.append(dict(pdb=pdb,resn=r[0],chain=r[1],resi=int(r[2]),atom=r[3],xyz=np.array([float(r[4]),float(r[5]),float(r[6])])))
    return pd.DataFrame(out)
def interface(a,b,cutoff=4.0):
    A=np.stack(a.xyz);B=np.stack(b.xyz)
    # chunk to bound memory; region is small
    hits=[]
    for i in range(len(A)):
        d=np.linalg.norm(B-A[i],axis=1)
        js=np.where(d<cutoff)[0]
        for j in js:hits.append((i,int(j),float(d[j])))
    h=pd.DataFrame(hits,columns=['ai','bj','dist'])
    ar=a.iloc[h.ai].reset_index(drop=True);br=b.iloc[h.bj].reset_index(drop=True)
    ar['dist']=h.dist; br['dist']=h.dist
    return ar,br,h
def ca_pairs(rec,ref):
    # exact residue-number and amino-acid matches, sufficient for the same mature receptor
    a=rec[(rec.atom=='CA')].copy();b=ref[(ref.atom=='CA')].copy()
    m=a.merge(b,on='resi',suffixes=('_rec','_ref'))
    m=m[m.resn_rec==m.resn_ref]
    return m
def kabsch(P,Q):
    pc=P.mean(0);qc=Q.mean(0);P0=P-pc;Q0=Q-qc
    U,s,Vt=np.linalg.svd(P0.T@Q0)
    d=np.sign(np.linalg.det(Vt.T@U.T))
    D=np.diag([1,1,d]);R=Vt.T@D@U.T
    return R,qc-pc@R.T
D={p:atoms(p) for p in ['6WGL','1IAR','3BPO']}
roles={'6WGL':{'heavy':'A','light':'B','rec':'C'},'1IAR':{'cyto':'A','rec':'B'},'3BPO':{'cyto':'A','rec':'B','cytor2':'C'}}
for p,rr in roles.items():
    for role,ch in rr.items():
        D[p+'_'+role]=D[p][D[p].chain==ch].reset_index(drop=True)
ref=D['6WGL_rec']; summaries={}; contacts={}
for cytokine,p in [('IL4','1IAR'),('IL13','3BPO')]:
    m=ca_pairs(D[p+'_rec'],ref)
    P=np.stack(D[p+'_rec'].loc[m.index_rec if 'index_rec' in m else 'index_rec','xyz']) if False else None
    # loc from merged source row indices: pandas merge names index columns only when non-default indices
    # Reset indices before merging to retain explicit source indices.
    rec=D[p+'_rec'].reset_index(names='ri').rename(columns={}); reff=ref.reset_index(names='fi')
    a=rec[rec.atom=='CA'];b=reff[reff.atom=='CA']
    m=a.merge(b,on='resi',suffixes=('_rec','_ref'));m=m[m.resn_rec==m.resn_ref]
    P=np.stack(rec.loc[m.ri,'xyz']);Q=np.stack(reff.loc[m.fi,'xyz'])
    R,t=kabsch(P,Q)
    transformed=np.stack(D[p+'_rec'].xyz)@R.T+t
    sup=np.stack(rec.loc[m.ri,'xyz'])@R.T+t
    rms=float(np.sqrt(np.mean(np.sum((sup-np.stack(reff.loc[m.fi,'xyz']))**2,axis=1))))
    # transform cytokine into 6WGL receptor frame
    cyto_xyz=np.stack(D[p+'_cyto'].xyz)@R.T+t
    # direct interfaces
    dr,db,hh=interface(ref,pd.concat([D['6WGL_heavy'],D['6WGL_light']]))
    cr,cc,hc=interface(D[p+'_rec'],D[p+'_cyto'])
    drug_res=set(zip(dr.resn,dr.resi));cyto_res=set(zip(cr.resn,cr.resi))
    # closest cytokine-Fab atom distances after superposition
    fab=np.stack(pd.concat([D['6WGL_heavy'],D['6WGL_light']]).xyz)
    mins=[]
    for xyz in cyto_xyz:
        mins.append(float(np.linalg.norm(fab-xyz,axis=1).min()))
    mins=np.array(mins)
    summaries[cytokine]={'aligned_CA':len(m),'receptor_superposition_RMSD_A':rms,
      'cytokine_IL4R_contacts_4A':len(hc),'cytokine_IL4R_interface_IL4R_residues':len(cyto_res),
      'dupilumab_IL4R_contacts_4A':len(hh),'dupilumab_interface_IL4R_residues':len(drug_res),
      'shared_IL4R_residues':len(drug_res&cyto_res),'shared_residue_ids':sorted(drug_res&cyto_res),
      'jaccard':len(drug_res&cyto_res)/len(drug_res|cyto_res),
      'superposed_cytokine_Fab_min_distance_A':float(mins.min()),
      'superposed_cytokine_atoms_within_3A_of_Fab':int((mins<3).sum()),
      'superposed_cytokine_atoms_within_2A_of_Fab':int((mins<2).sum())}
    cutoff_results={}
    for cutoff in [3.5,4.0,4.5,5.0]:
        cdr,cdb,ch=interface(ref,pd.concat([D['6WGL_heavy'],D['6WGL_light']]),cutoff)
        ccr,ccc,cch=interface(D[p+'_rec'],D[p+'_cyto'],cutoff)
        drs=set(zip(cdr.resn,cdr.resi));ccs=set(zip(ccr.resn,ccr.resi))
        cutoff_results[str(cutoff)]={'dupilumab_IL4R_contacts':len(ch),'cytokine_IL4R_contacts':len(cch),'shared_IL4R_residues':len(drs&ccs)}
    summaries[cytokine]['cutoff_sensitivity']=cutoff_results
    contacts[cytokine+'_IL4R']=cr.drop_duplicates(['resn','resi','atom'])[['resn','resi','atom','dist']].to_dict('records')
contacts['dupilumab_IL4R']=dr.drop_duplicates(['resn','resi','atom'])[['resn','resi','atom','dist']].to_dict('records')
fab_res=db[['chain','resn','resi']].drop_duplicates().sort_values(['chain','resi'])
fab_res.to_csv('/app/analysis/dupilumab_Fab_interface_residues.csv',index=False)
summaries['dupilumab_Fab_interface_by_chain']={ch:{'residues':sorted(g.resi.tolist()),'max_residue':int(g.resi.max())} for ch,g in fab_res.groupby('chain')}
Path('/app/analysis/structure_interface_results.json').write_text(json.dumps({'summaries':summaries,'contacts':contacts},indent=2))
print(json.dumps(summaries,indent=2))
for k,v in contacts.items():
    pd.DataFrame(v).to_csv('/app/analysis/'+k+'_contacts.csv',index=False)
