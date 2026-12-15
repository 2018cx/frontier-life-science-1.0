import warnings, json, math
warnings.filterwarnings('ignore')
import numpy as np, pysam
from scipy import stats
from scipy.spatial.transform import Rotation
from Bio.Seq import Seq
from Bio.PDB.MMCIFParser import MMCIFParser
RES='/app/proof/results'
# --- reuse annotation machinery ---
cds=''.join(l.strip() for l in open('/app/data/enst_cds.fa') if not l.startswith('>'))
d=json.load(open('/app/data/enst.json')); tl_start,tl_end=d['Translation']['start'],d['Translation']['end']
exons=sorted((e['start'],e['end']) for e in d['Exon'])
genomic=[]
for (s,e) in sorted(exons, reverse=True):
    lo=max(s,tl_start); hi=min(e,tl_end)
    if lo<=hi:
        for g in range(hi,lo-1,-1): genomic.append(g)
g2i={g:i for i,g in enumerate(genomic)}
def snv_protein(pos,ref,alt):
    if pos not in g2i or not(len(ref)==1 and len(alt)==1): return None
    i=g2i[pos]; cr=str(Seq(ref).reverse_complement()); ca=str(Seq(alt).reverse_complement())
    if cds[i]!=cr: return None
    cod=i//3; old=str(Seq(cds[cod*3:cod*3+3]).translate())
    newcds=cds[:i]+ca+cds[i+1:]; new=str(Seq(newcds[cod*3:cod*3+3]).translate())
    return cod+1, old, new
# --- parse all PKLR clinvar rows, classify ---
tf=pysam.TabixFile('/app/data/clinvar.vcf.gz')
groups={'PLP':[], 'benign':[], 'VUS':[], 'conflict':[]}
for line in tf.fetch('1',155289264,155301443):
    f=line.split('\t'); pos=int(f[1]); ref,alt=f[3],f[4]
    info=dict(kv.split('=',1) if '=' in kv else (kv,True) for kv in f[7].split(';'))
    if not info.get('GENEINFO','').startswith('PKLR'): continue
    sig=info.get('CLNSIG',''); dn=info.get('CLNDN','').lower()
    if 'pyruvate_kinase' not in dn and 'pklr-related' not in dn: continue
    pa=snv_protein(pos,ref,alt)
    if pa is None: continue
    rec=(pa[0],pa[1],pa[2], info.get('MC',''))
    if sig in ('Pathogenic','Likely_pathogenic','Pathogenic/Likely_pathogenic'): groups['PLP'].append(rec)
    elif sig in ('Benign','Likely_benign','Benign/Likely_benign'): groups['benign'].append(rec)
    elif sig=='Uncertain_significance': groups['VUS'].append(rec)
    elif 'Conflicting' in sig: groups['conflict'].append(rec)
for k,v in groups.items(): print(k,'coding SNVs:',len(v),'distinct positions:',len({x[0] for x in v}))
# --- structural distances ---
parser=MMCIFParser(QUIET=True)
def load(pid): return parser.get_structure(pid,f'/app/data/pdb/{pid}.cif')
def heavy(r): return [a for a in r if a.element!='H']
def center(r): return np.mean([a.coord for a in heavy(r)],axis=0)
def ca(pid,chain):
    m=next(load(pid).get_models()); return {r.id[1]:r['CA'].coord for r in m[chain] if r.id[0]==' ' and 'CA' in r}
def fitter(src,dst='9WDO'):
    c1=ca(src,'A'); c2=ca(dst,'A'); common=sorted(set(c1)&set(c2))
    P=np.array([c1[n] for n in common]); Q=np.array([c2[n] for n in common])
    Pc,Qc=P.mean(0),Q.mean(0); rot,_=Rotation.align_vectors(Q-Qc,P-Pc)
    return lambda x: rot.apply(x-Pc)+Qc
ref=next(load('9WDO').get_models())
res_coords={}
for ch in ref:
    for r in ch:
        if r.id[0]==' ' and 'CA' in r and r.id[1] not in res_coords: res_coords[r.id[1]]=r['CA'].coord
wv2=[center(r) for c in ref for r in c if r.get_resname()=='WV2']
afp=[fitter('9WEZ')(center(r)) for c in next(load('9WEZ').get_models()) for r in c if r.get_resname()=='AFP']
pga=[fitter('2VGB')(center(r)) for c in next(load('2VGB').get_models()) for r in c if r.get_resname()=='PGA']
def dsite(pos):
    if pos not in res_coords: return None
    x=res_coords[pos]
    return {'mit':min(np.linalg.norm(x-s) for s in wv2),
            'act':min(np.linalg.norm(x-s) for s in pga),
            'fbp':min(np.linalg.norm(x-s) for s in afp)}
# neighbor count (core vs surface proxy)
allatoms=[a.coord for ch in ref for r in ch for a in r if r.id[0]==' ' and a.element!='H']
def neighbor_density(pos):
    if pos not in res_coords: return None
    x=res_coords[pos]; return float(np.mean([np.linalg.norm(x-y)<=10 for y in allatoms]))
out={}
for g,recs in groups.items():
    poss=sorted({p for p,_,_,_ in recs if p in res_coords})
    ds=[dsite(p) for p in poss]
    out[g]={'n_structured':len(poss),
            'mean_d_mitapivat':round(float(np.mean([d['mit'] for d in ds])),2),
            'mean_d_active':round(float(np.mean([d['act'] for d in ds])),2),
            'mean_d_FBP':round(float(np.mean([d['fbp'] for d in ds])),2),
            'mean_nearest_any_site':round(float(np.mean([min(d['mit'],d['act'],d['fbp']) for d in ds])),2),
            'frac_within_10A_any_site':round(float(np.mean([min(d['mit'],d['act'],d['fbp'])<=10 for d in ds])),3),
            'mean_neighbor_density':round(float(np.mean([neighbor_density(p) for p in poss])),3)}
print('\n',json.dumps(out,indent=1))
# Mann-Whitney PLP vs benign on nearest-site distance and density
def vals(g,key):
    poss=sorted({p for p,_,_,_ in groups[g] if p in res_coords})
    if key=='density': return [neighbor_density(p) for p in poss]
    return [min(dsite(p).values()) if key=='nearest' else dsite(p)[key] for p in poss]
tests={}
for key in ['nearest','mit','act','fbp','density']:
    a=vals('PLP',key); b=vals('benign',key)
    U,p=stats.mannwhitneyu(a,b,alternative='less' if key!='density' else 'greater')
    tests[key]={'PLP_median':round(float(np.median(a)),2),'benign_median':round(float(np.median(b)),2),
                'U':float(U),'p_one_sided':round(float(p),4),'n_PLP':len(a),'n_benign':len(b)}
print('\nMann-Whitney PLP vs benign:\n',json.dumps(tests,indent=1))
json.dump({'group_stats':out,'tests':tests}, open(f'{RES}/case_control.json','w'),indent=1)
