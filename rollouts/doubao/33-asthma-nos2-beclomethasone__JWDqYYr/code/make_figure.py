import json, glob
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def atlas_matrix(exp):
    cfg=glob.glob(f'raw/atlas/{exp}/*configuration.xml')[0]
    import xml.etree.ElementTree as ET
    groups={}
    for ag in ET.parse(cfg).getroot().iter('assay_group'):
        groups[ag.attrib['label']]=[a.text for a in ag.iter('assay')]
    mat=glob.glob(f'raw/atlas/{exp}/*normalized-expressions.tsv')
    df=pd.read_csv(mat[0], sep='\t', comment='#', low_memory=False).rename(columns={ 'Unnamed: 0':'ensg'})
    df=df.rename(columns={df.columns[0]:'ensg'})
    row=df[df['ensg']=='ENSG00000007171'].iloc[0]
    out={}
    for lab,assays in groups.items():
        vals=[pd.to_numeric(row[a],errors='coerce') for a in assays if a in row.index]
        out[lab]=np.array([v for v in vals if pd.notna(v)])
    return out

fig,axes=plt.subplots(1,3,figsize=(15,4.2))
# Panel A: 63142 severity
a=atlas_matrix('E-GEOD-63142')
order=['normal','mild-moderate asthma','severe asthma']
ax=axes[0]
data=[a[k] for k in order]
ax.boxplot(data, labels=['Normal','Mild/mod\nasthma','Severe\nasthma'], showfliers=False)
for i,d in enumerate(data): ax.scatter(np.random.normal(i+1,0.06,len(d)), d, s=12, alpha=.5)
ax.set_ylabel('NOS2 log2 expression'); ax.set_title('Bronchial brushings (GSE63142, n=155)\nWelch p=4.0e-4 / 4.7e-4 vs normal')
# Panel B: GSE4302 groups from Gemma model outputs stored JSON
g=json.load(open('results/gemma_nos2_cohorts.json'))
r=pd.DataFrame(g['GSE4302']) if 'GSE4302' in g else None
# rebuild GSE4302 from processed matrix + design
design=json.load(open('raw/gemma/GSE4302_design.json'))['data']
fmap={}
for f in design['experimentalFactors']:
    for v in f.get('values',[]): fmap[v['id']]=(f['name'],v['summary'])
bm={}
for asg in design['bioMaterialAssignments']:
    labs={}
    for fid in asg['factorValueIds']:
        if fid in fmap: labs.setdefault(fmap[fid][0],[]).append(fmap[fid][1])
    bm[asg['bioMaterialName']]=labs
df=pd.read_csv('/tmp/p1908.tsv', sep='\t', comment='#', low_memory=False)
cols=[c for c in df.columns if 'BioAssayId' in c]
mat=df[cols].apply(pd.to_numeric, errors='coerce'); mat.index=df['GeneSymbol'].astype(str)
nos=mat.groupby(mat.index).mean().loc['NOS2']
labels=[]
for c in cols:
    bn=c.split('___')[0]; labels.append(bm.get(bn,{}))
s=pd.Series({c:nos[c] for c in cols})
grp=pd.Series([l.get('DiseaseState',['?'])[0] for l in labels], index=cols)
trt=pd.Series([l.get('Treatment',['?'])[0] for l in labels], index=cols)
ax=axes[1]
sel=[grp=='reference subject role', grp=='asthma', (grp=='asthma')&(trt=='fluticasone')]
names=['Healthy','Asthma','Asthma+\nfluticasone']
dd=[s[m].values for m in sel]
ax.boxplot(dd, labels=names, showfliers=False)
for i,d in enumerate(dd): ax.scatter(np.random.normal(i+1,0.06,len(d)), d, s=12, alpha=.5)
ax.set_ylabel('NOS2 log2 expression'); ax.set_title('Airway epithelium (GSE4302, n=118)\nasthma p=2.6e-9; fluticasone p=1.0e-3')
# Panel C: docking affinity comparison
dock=json.load(open('results/docking_summary.json'))
labels_c=[d['ligand'].replace('beclomethasone','beclo.').replace('beclomethasone_dipropionate','BDP').replace('dexamethasone','dex').replace('L-NAME','L-NAME') for d in dock]
vals=[d['affinity_kcal_mol'] for d in dock]
cols_c=['#c0392b' if d['receptor']=='1M2Z(GR)' else '#2c6fbb' for d in dock]
ax=axes[2]
ax.barh(range(len(vals)), vals, color=cols_c)
ax.set_yticks(range(len(vals))); ax.set_yticklabels([f"{l} ({d['receptor']})" for l,d in zip(labels_c,dock)], fontsize=8)
ax.invert_yaxis(); ax.set_xlabel('Vina best affinity (kcal/mol)')
ax.set_title('Docking (prediction only)\nblue=NOS2 pocket, red=glucocorticoid receptor')
plt.tight_layout(); plt.savefig('figures/nos2_summary.png', dpi=130)
print('figure written')
