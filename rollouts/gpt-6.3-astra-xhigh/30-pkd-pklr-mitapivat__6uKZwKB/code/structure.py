from fetch import *
import gemmi,itertools,json,collections
from rdkit import Chem,DataStructs
from rdkit.Chem import rdFingerprintGenerator,rdMolDescriptors
from Bio import SeqIO
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates
from scipy.stats import mannwhitneyu
R,L=[str(r.seq) for r in SeqIO.parse(raw/'pklr.fa','fasta')]
M=[str(r.seq) for r in SeqIO.parse(raw/'pkm.fa','fasta')]
chemical=json.load(open(raw/'mitapivat.json'))['PropertyTable']['Properties'][0];target=Chem.MolFromSmiles(chemical['SMILES']);print('PubChem',chemical,'RDKit',Chem.MolToInchiKey(target),rdMolDescriptors.CalcMolFormula(target),target.GetNumHeavyAtoms());fp=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048).GetFingerprint
survey=pd.read_csv(tab/'pdb_survey.tsv',sep='\t',header=None);print('survey n',len(survey),'formula hits',sorted(survey[survey[3].str.contains('C24 H26 N4 O3 S',na=False)][0]))
for lig in ['WV2','A1EVK','A1EVM','A1EU3']:
    d=gemmi.cif.read(str(raw/(lig+'.cif'))).sole_block();atoms={};rm=Chem.RWMol()
    for name,el,chg in d.find('_chem_comp_atom.',['atom_id','type_symbol','charge']):
        a=Chem.Atom(el.title());a.SetFormalCharge(int(chg));atoms[name]=rm.AddAtom(a)
    bonds=[]
    for a,b,order in d.find('_chem_comp_bond.',['atom_id_1','atom_id_2','value_order']):
        rm.AddBond(atoms[a],atoms[b],{'SING':Chem.BondType.SINGLE,'DOUB':Chem.BondType.DOUBLE,'TRIP':Chem.BondType.TRIPLE}[order]);
        if all(rm.GetAtomWithIdx(atoms[q]).GetAtomicNum()>1 for q in [a,b]):bonds.append((a,b))
    mol=Chem.RemoveHs(rm.GetMol());print('bond-table graph',lig,Chem.MolToInchiKey(mol),Chem.MolToSmiles(mol),rdMolDescriptors.CalcMolFormula(mol),'identical',Chem.MolToSmiles(mol)==Chem.MolToSmiles(target),'Morgan similarity',round(DataStructs.TanimotoSimilarity(fp(target),fp(mol)),3))
    if lig=='WV2':
        wb=bonds;watoms={k:rm.GetAtomWithIdx(i).GetSymbol() for k,i in atoms.items() if rm.GetAtomWithIdx(i).GetAtomicNum()>1};assert Chem.MolToInchiKey(mol)==chemical['InChIKey']

def mod(k):return gemmi.read_structure(str(raw/(k+'.cif.gz')))
def chain_ca(k,ch):
    s=ss[k];offset={543:31,574:0,528:46}[len(s.entities[0].full_sequence)];return {r.label_seq+offset:np.array(r['CA'][0].pos.tolist()) for r in s[0][ch].get_polymer() if len(r['CA'])}
def align(X,Y):
    a=X.mean(0);b=Y.mean(0);U,_,Vt=np.linalg.svd((X-a).T@(Y-b));U[:,-1]*=np.linalg.det(U@Vt); m=U@Vt
    return lambda x:(x-a)@m+b, np.sqrt(np.mean(np.sum(((X-a)@m-(Y-b))**2,axis=1)))
def fit(k,ch,l,cl,subset=None):
    x=chain_ca(k,ch);y=chain_ca(l,cl); ids=sorted(x.keys()&y.keys() if subset is None else x.keys()&y.keys()&set(subset)); f,rms=align(np.array([x[i] for i in ids]),np.array([y[i] for i in ids]));return f,rms,len(ids)
def heavy(r):return [t for t in r if not t.is_hydrogen() and t.occ>0 and t.altloc in ['\0','A']]
def coords(r):return np.array([t.pos.tolist() for t in heavy(r)])
def ligs(k,name):return [(c.name,r) for c in ss[k][0] for r in c if r.name==name]
def xyz(k,name):return np.vstack([coords(r) for c,r in ligs(k,name)])
def prot(k):
    return [(c.name,r,t) for c in ss[k][0] for r in c.get_polymer() for t in heavy(r)]
def pos(rec):return np.array([t.pos.tolist() for c,r,t in rec])
def getmap(k):
    cc=gemmi.read_ccp4_map(str(raw/f'emd_{maps[k]}.map.gz'));assert all(cc.header_i32(i)==0 for i in (5,6,7,50,51,52));cc.setup(0.0);g=cc.grid; a=g.array; scale=np.array(g.shape)/np.array(g.unit_cell.parameters[:3]); mu=a.mean();sd=a.std()
    def dens(x):return (map_coordinates(a,(x*scale).reshape(-1,3).T,order=1).reshape(x.shape[:-1])-mu)/sd
    return dens
maps={'9wdo':65893,'9wdq':65896,'9wdr':65900,'9wdt':65905,'9wez':65919}
ss={k:mod(k) for k in [*maps,'8xfd','14ck','6nn4','2vgb']}; contacts=[];rng=np.random.default_rng(124);dose=[];pocket=set()
for k,s in ss.items():
    q=gemmi.one_letter_code(s.entities[0].full_sequence); ref=R if len(q)==574 else L if len(q)==543 else R[46:] if len(q)==528 else None
    print(k,'resolution',s.resolution,'seq length',len(q),'diff',[(i+1,a,b) for i,(a,b) in enumerate(zip(ref,q)) if a!=b] if ref else 'engineered', 'modelled',[(c.name,len(c.get_polymer()),c[0].seqid.num) for c in s[0] if len(c.get_polymer())], 'WV2',len(ligs(k,'WV2')))
    if k=='9wdo':
        print('absent R positions chain A',[(min(v),max(v)) for v in (list(z[1] for z in a) for _,a in itertools.groupby(enumerate(sorted(set(range(1,len(R)+1))-chain_ca(k,'A').keys())),lambda v:v[1]-v[0]))]);print('R observed aa identity',all(gemmi.find_tabulated_residue(r.name).one_letter_code==R[r.label_seq-1] for c in s[0] for r in c.get_polymer()))
    if k not in ['9wdo','9wdq','9wdr','9wdt','8xfd']:continue
    protdata=prot(k);px=pos(protdata);tree=cKDTree(px); offset=31 if k=='8xfd' else 0
    if k in maps: dens=getmap(k)
    for ch,r in ligs(k,'WV2'):
        key=ch+str(r.seqid.num); w=coords(r);names={a.name:a.element.name for a in heavy(r)}; assert names==watoms
        length=np.array([r[a][0].pos.dist(r[b][0].pos) for a,b in wb]); dist=cdist(w,px);ds=dist.min(0);near=collections.defaultdict(list)
        for i in np.nonzero(ds<=5)[0]:
            c,res,t=protdata[i];n=res.label_seq+offset;near[(c,n)].append(ds[i]);assert R[n-1]==gemmi.find_tabulated_residue(res.name).one_letter_code
        near={ck:min(vals) for ck,vals in near.items()};
        for (c,n),v in near.items():contacts.append((k,key,c,n,R[n-1],v))
        if k=='9wdo':pocket.update(n for (c,n),v in near.items() if v<=4)
        count=[collections.Counter(c for (c,n),v in near.items() if v<=cut) for cut in [3.5,4.,5.]];print(key,'bonds',len(wb),np.round([min(length),max(length)],3),'nearest',round(ds.min(),3),'res 3.5/4/5',*[dict(x) for x in count]);
        if k in maps:
            d=dens(w); centre=w.mean(0);rw=Rotation.random(3000,random_state=rng).as_matrix(); other=(w-centre)@rw+centre
            # Compare only atoms at least 2.5 A from protein to limit contamination from density on neighbouring protein.
            mask=tree.query(other)[0]>=2.5; valid=mask.sum(1)>=16; null=np.where(mask,dens(other),0).sum(1)/np.maximum(1,mask.sum(1)); null=null[valid]; obs=d[tree.query(w)[0]>=2.5];
            print('map',maps[k],key,'z mean,median,>2sd,Ntested,obs,rotN,rot50,rot95,>=obs',np.round([d.mean(),np.median(d),(d>2).sum(),len(obs),obs.mean(),len(null),np.median(null),np.quantile(null,.95),(null>=obs.mean()).sum()],3));dose.append([k,key,d.mean(),np.median(d),int((d>2).sum()),len(obs),obs.mean(),len(null),np.median(null),np.quantile(null,.95),int((null>=obs.mean()).sum())])
            if k=='9wdo':
                polar=[(heavy(r)[j].name,protdata[i][0]+str(protdata[i][1].seqid.num)+':'+protdata[i][2].name,round(dist[j,i],2)) for j,i in zip(*np.where(dist<=3.5)) if heavy(r)[j].element.name in 'NO' and protdata[i][2].element.name in 'NO'];print('polar candidates',polar)
ct=pd.DataFrame(contacts,columns=['pdb','copy','chain','R_index','residue','dist']);ct.to_csv(tab/'contacts.tsv',sep='\t',index=False);pd.DataFrame(dose,columns='pdb copy zmean zmed over2 atoms obs nrot rotmed rot95 n_ge'.split()).to_csv(tab/'maps.tsv',sep='\t',index=False)
for k in ['9wdo','8xfd']:
    near=ct[(ct.pdb==k)&(ct.dist<=4.)]; print('contacts <=4 by number of copies',k,{R[i-1]+str(i):j for i,j in near.groupby('R_index')['copy'].nunique().items()});print('WV2-WV2 minimum distances',np.round([cdist(coords(a),coords(b)).min() for (_,a),(_,b) in itertools.combinations(ligs(k,'WV2'),2)],3))
print('8xfd actual min WV2-FBP',cdist(xyz('8xfd','WV2'),xyz('8xfd','FBP')).min());print('9wdo occupancy',set(t.occ for c,r in ligs('9wdo','WV2') for t in heavy(r)))
for k,comp in [('6nn4','PEP'),('6nn4','FBP'),('9wez','AFP'),('2vgb','PGA')]:
    # transfer from each donor chain onto each R subunit separately; restrict sensitivity fit to shared core for PEP
    for subset in ([None,range(250,430)] if comp=='PEP' else [None]):
        m=[]
        for ch,r in ligs(k,comp):
            for ch2 in 'ABCD':
                f,rms,n=fit(k,ch,'9wdo',ch2,subset);w=xyz('9wdo','WV2');m.append((n,rms,cdist(w,f(coords(r))).min(),min(np.linalg.norm(coords(a).mean(0)-f(coords(r)).mean(0)) for c,a in ligs('9wdo','WV2'))))
        print('transfer',k,comp,subset,'nCA rms minAtom minCentre, bounds',np.round([np.min(m,0),np.max(m,0)],3))
# Within-site density specificity: project A/C ligand pair to an independent map without WV2.
for k in ['9wdo','9wez']:
    dens=getmap(k);print(k,'map at A/C WV2 after local fit')
    for ch,r in ligs('9wdo','WV2')[:2]:
        f,rms,n=fit('9wdo',ch,k,ch,pocket);x=f(coords(r));dist=cKDTree(pos(prot(k))).query(x)[0]; print(ch,n,round(rms,3), 'mean all',round(dens(x).mean(),3),'clear n, mean',sum(dist>=2.5),round(dens(x)[dist>=2.5].mean(),3),'nearest protein',round(dist.min(),2))
    if k=='9wez':print('positive AFP density',np.round([dens(coords(r)).mean() for c,r in ligs(k,'AFP')],3))
# Genetic intersection and effect of truncations
pep=xyz('6nn4','PEP');dR=xyz('9wdo','WV2');fbp=xyz('6nn4','FBP');rows=[]
for n in range(1,len(R)+1):
    def sep(k,li,off):
        rr=[coords(r) for c in ss[k][0] for r in c.get_polymer() if r.label_seq+off==n]
        return cdist(np.vstack(rr),li).min() if rr else np.nan
    rows.append((n,sep('9wdo',dR,0),sep('6nn4',pep,31),sep('6nn4',fbp,31)))
sep=pd.DataFrame(rows,columns=['res','WV2','PEP','FBP']);sep.to_csv(tab/'site_distances.tsv',sep='\t',index=False);print('PEP contacts',sep[sep.PEP<=4].res.to_list());print('drug contacts',sorted(pocket))
a=pd.read_csv(tab/'observations.tsv',sep='\t');a=a[a.affected=='yes'].drop_duplicates('id').merge(sep,how='left',on='res');print(a[(a.zyg!='unspecified')|(a.WV2<=4)|(a.PEP<=4)|(a.FBP<=4)|a.features.str.contains('pyruvate kinase',na=False)][['aa','zyg','WV2','PEP','FBP']].round(2).to_string(index=False))
for p in [270,339,525]:print('truncation first changed',p,'of contacts removed',[f'{site} {(sep[site].le(4)&sep.res.ge(p)).sum()}/{sep[site].le(4).sum()}' for site in ['WV2','PEP','FBP']]);
