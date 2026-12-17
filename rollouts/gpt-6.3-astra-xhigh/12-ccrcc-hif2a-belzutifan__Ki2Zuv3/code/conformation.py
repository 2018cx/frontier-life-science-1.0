"""Conformation sensitivity of an unrelaxed ligand transfer. No claims of binding free energy."""
from structure import *
from Bio.PDB.vectors import Vector,calc_dihedral

def kabsch(source,target,subset):
    n=sorted(source.keys() & target.keys() & set(subset)); X,Y=[xyz(a[j]['CA'][0] for j in n) for a in [source,target]]
    x,y=X.mean(0),Y.mean(0); u,_,v=np.linalg.svd((X-x).T@(Y-y));R=u@np.diag([1,1,np.linalg.det(u@v)])@v
    return len(n),lambda z:(z-x)@R+y

def run():
    m=domain('7w80');l=xyz(ligand('7w80'));pocket={i for i,r in m.items() if cdist(xyz(r),l).min()<=5}
    rows=[]
    for p in list(pairs)+['1p97','2a24']:
        if p in pairs:models=[domain(p)]
        else:
            st=struct(p);b=cif(p)
            row=next(r for r in b.find('_struct_ref_seq.',['pdbx_strand_id','pdbx_db_accession','db_align_beg','db_align_end','pdbx_auth_seq_align_beg']) if r[0]=='A')
            lo,hi,beg=map(int,list(row)[2:]);assert row[1]=='Q99814'
            models=[{r.seqid.num-beg+lo:r.clone() for r in model['A'] if lo<=r.seqid.num-beg+lo<=hi} for model in st]
            assert all(len(d)==hi-lo+1 and all(aa(r)==seq['Q99814'][i-1] for i,r in d.items()) for d in models)
            print(p,text(b.find_value('_exptl.method')),len(models),'models; author offset to Q99814',lo-beg,'matched native range',lo,hi)
        for k,d in enumerate(models,1):
            chi=[np.degrees(calc_dihedral(*(Vector(pos(d[252][at][0])) for at in quad))) for quad in [['N','CA','CB','CG'],['CA','CB','CG','SD'],['CB','CG','SD','CE']]]
            for name,subset in [('global',m.keys()),('pocket',pocket)]:
                n,tx=kabsch(m,d,subset);lp=tx(l);ds={i:cdist(xyz(r),lp) for i,r in d.items()}
                dist=np.vstack(list(ds.values()));idx=min(ds,key=lambda r:ds[r].min()); severe=[i for i in ds if ds[i].min()<2]
                rows.append(dict(pdb=p,model=k,fit=name,N_CA=n,closest=idx,dmin=dist.min(),M252=ds[252].min(),pairs_under2=(dist<2).sum(),pairs_under2_5=(dist<2.5).sum(),M252_under2_5=(ds[252]<2.5).sum(),severe_res=','.join(map(str,severe)),M252_chi1=chi[0],M252_chi2=chi[1],M252_chi3=chi[2]))
    write('conformations',rows);df=pd.DataFrame(rows);print(df[~df.pdb.isin(['1p97','2a24'])].round(3).to_string(index=False))
    for (p,name),block in df.groupby(['pdb','fit']):
        if len(block)==1: continue
        print(p,name,'n',len(block),'any distance <2',sum(block.dmin<2),'M252 <2',sum(block.M252<2),'min dist range + median',block.dmin.min(),block.dmin.max(),block.dmin.median())
if __name__=='__main__':run()
