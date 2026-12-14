import glob, os, re
import numpy as np, pandas as pd

POCKET = {862:'His862',871:'Gly871',878:'Arg878',894:'Gly894',896:'Tyr896',
          897:'Phe897',903:'Lys903',904:'Ser904',907:'Tyr907',988:'Glu988'}

def parse_atoms(path, model1=True):
    out=[]; on=True; has_models=False
    txt=open(path).read()
    if 'MODEL' in txt: has_models=True
    for line in txt.splitlines():
        if line.startswith('MODEL'):
            on = line.strip().endswith('1'); continue
        if line.startswith('ENDMDL'):
            if has_models and model1: on=False
            continue
        if line.startswith(('ATOM','HETATM')) and on:
            out.append({'name':line[12:16].strip(),'res':line[17:20].strip(),
                        'resseq':int(line[22:26]),
                        'xyz':np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])]),
                        'atype':line[77:79].strip()})
    return out

def centroid(path):
    a=parse_atoms(path); return np.mean([x['xyz'] for x in a],0)

def heavy_rmsd(ref, dock):
    a=parse_atoms(ref); b=parse_atoms(dock)
    assert len(a)==len(b), (ref,len(a),len(b))
    idx=[i for i,x in enumerate(a) if x['atype'] not in ('H','HD','HS')]
    A=np.array([a[i]['xyz'] for i in idx]); B=np.array([b[i]['xyz'] for i in idx])
    return float(np.sqrt(((A-B)**2).sum(1).mean())), len(idx)

def best_affinity(logpath):
    for line in open(logpath):
        m=re.match(r'\s*1\s+(-?\d+\.\d+)',line)
        if m: return float(m.group(1))
    return np.nan

def protein_by_res(pdbqt):
    d={}
    for a in parse_atoms(pdbqt): d.setdefault(a['resseq'],[]).append(a)
    return d

def contacts(lig_pdbqt, rec_pdbqt):
    lig=[a for a in parse_atoms(lig_pdbqt) if a['atype'] not in ('H','HD','HS')]
    prot=protein_by_res(rec_pdbqt); res=[]; hb=[]
    for rseq in POCKET:
        if rseq not in prot: continue
        dmin=9; pair=None
        for la in lig:
            for pa in prot[rseq]:
                d=np.linalg.norm(la['xyz']-pa['xyz'])
                if d<dmin: dmin=d; pair=(la['name'],pa['name'],pa['atype'])
        if dmin<=4.0: res.append((POCKET[rseq],round(float(dmin),2),pair))
        for la in lig:
            if la['atype'] in ('OA','NA','SA'):
                for pa in prot[rseq]:
                    if pa['name'] in ('N','O','OG','OG1','OE1','OE2','NZ','OH'):
                        d=np.linalg.norm(la['xyz']-pa['xyz'])
                        if d<=3.3: hb.append((POCKET[rseq],pa['name'],la['name'],round(float(d),2)))
    return sorted(res,key=lambda x:x[1]), sorted(set(hb))

def main():
    recfile={'6NRH':'rec6NRH_vina.pdbqt','6VKKmk':'rec6VKK.pdbqt','6VKKob':'rec6VKK_ob_vina.pdbqt'}
    native={'6NRH':('KYP_ref.pdbqt','KYP_native.pdb'),'6VKKmk':('RPB.pdbqt','RPB_native.pdb'),
            '6VKKob':('RPB.pdbqt','RPB_native.pdb')}
    rows=[]
    for j in sorted(glob.glob('dock_run2/*.pdbqt')):
        base=os.path.basename(j)[:-6]; sys,lig,seed=base.split('__')
        aff=best_affinity(j.replace('.pdbqt','.log'))
        _,natpdb=native[sys]
        dcent=float(np.linalg.norm(centroid(j)-centroid(natpdb)))
        ct,hb=contacts(j,recfile[sys])
        rows.append({'system':sys,'ligand':lig,'seed':seed,'affinity':aff,
                     'centroid_dist_native_A':round(dcent,2),
                     'contacts':';'.join(f'{r}:{d}' for r,d,_ in ct),
                     'H_bonds':';'.join(f'{r}.{pn}-{ln}({d})' for r,pn,ln,d in hb)})
    df=pd.DataFrame(rows)
    df.to_csv('out_docking_raw.csv',index=False)
    agg=df.groupby(['system','ligand']).agg(
        aff_mean=('affinity','mean'),aff_sd=('affinity','std'),aff_best=('affinity','min'),
        centroid_dist_mean=('centroid_dist_native_A','mean'),
        centroid_dist_min=('centroid_dist_native_A','min')).round(2)
    print(agg.to_string()); agg.to_csv('out_docking_summary.csv')
    print('\nRedock heavy-atom RMSD vs crystal pose:')
    for sys,tag in [('6NRH','KYPref'),('6VKKmk','RPB'),('6VKKob','RPB')]:
        ref=native[sys][0]; vals=[]
        for j in sorted(glob.glob(f'dock_run2/{sys}__{tag}__seed*.pdbqt')):
            r,n=heavy_rmsd(ref,j); vals.append((os.path.basename(j),r,best_affinity(j.replace('.pdbqt','.log'))))
        for v in vals: print(' ',sys,v[0],f'RMSD={v[1]:.2f} A aff={v[2]}')
    print('\nBest-pose detail (per system/ligand, most negative affinity seed):')
    for (sys,lig),g in df.groupby(['system','ligand']):
        b=g.loc[g.affinity.idxmin()]
        print(f"  {sys:7s} {lig:9s} aff={b.affinity} dcent={b.centroid_dist_native_A} contacts=[{b.contacts}] Hbond=[{b.H_bonds}]")

if __name__=='__main__':
    main()
