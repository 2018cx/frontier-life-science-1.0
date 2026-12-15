import json, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R='/app/proof/results'
cv=json.load(open(f'{R}/clinvar_summary.json'))
gn=json.load(open(f'{R}/gnomad_plp_frequencies.json'))
vm=json.load(open(f'{R}/variant_mapping.json'))
sv3=json.load(open(f'{R}/structure_v3.json'))
fig,ax=plt.subplots(2,2,figsize=(13,9))
# 1. ClinVar significance in PKD records
order=['Pathogenic','Likely_pathogenic','Pathogenic/Likely_pathogenic','Uncertain_significance',
       'Conflicting_classifications_of_pathogenicity','Likely_benign','Benign','Benign/Likely_benign','Affects']
sig=cv['pkd_sig']; vals=[sig.get(k,0) for k in order]
labels=[k.replace('_',' ').replace('Pathogenic/Likely pathogenic','P/LP') for k in order]
colors=['#b2182b','#d6604d','#d6604d','#999999','#f0a05a','#4393c3','#2166ac','#2166ac','#777777']
ax[0,0].barh(labels[::-1], vals[::-1], color=colors[::-1])
for i,v in enumerate(vals[::-1]): ax[0,0].text(v+0.5,i,str(v),va='center',fontsize=9)
ax[0,0].set_title('ClinVar records in PKLR annotated to PK deficiency\n(199 records)')
ax[0,0].set_xlabel('number of variant records')
# 2. gnomAD AF distribution of PLP alleles
afs=[r['af_genome'] for r in gn if r['af_genome'] not in (None,0)]
absent=sum(1 for r in gn if r['status']=='absent_in_gnomad_r4')
ax[0,1].hist(np.log10(afs),bins=15,color='#8c510a',edgecolor='white')
ax[0,1].axvline(np.log10(1e-3),color='red',ls='--',lw=1,label='AF=1e-3')
ax[0,1].set_title(f'gnomAD v4 genome AF of 73 P/LP PKLR alleles\n{absent} absent; observed median AF=1.3e-5')
ax[0,1].set_xlabel('log10(allele frequency)'); ax[0,1].legend(fontsize=8)
# 3. variant distance to functional sites
rows=vm['per_row']; miss=[r for r in rows if r['kind']=='missense' and r['d_mitapivat']]
pos=[r['pos'] for r in miss]
ax[1,0].scatter(pos,[r['d_mitapivat'] for r in miss],s=28,label='to mitapivat pocket',color='#b2182b')
ax[1,0].scatter(pos,[r['d_active_site'] for r in miss],s=28,marker='^',label='to active site (PGA)',color='#2166ac')
ax[1,0].scatter(pos,[r['d_FBP_pocket'] for r in miss],s=28,marker='s',label='to FBP pocket',color='#1b7837')
ax[1,0].axhline(10,color='gray',ls=':',lw=1)
ax[1,0].set_xlabel('UniProt residue position (R-type)'); ax[1,0].set_ylabel('CA distance (Å)')
ax[1,0].set_title('P/LP missense variants vs functional sites'); ax[1,0].legend(fontsize=8)
# 4. ligand site center distances
ov=sv3['pocket_center_overlap']
names=['FT-4202\n(same pocket)','FBP\n(distinct pocket)']
d1=[p['center_dist_A'] for p in ov['9W81']['pairs']]
d2=[p['center_dist_A'] for p in ov['9WEZ']['pairs']]
bp=ax[1,1].boxplot([d1,d2],labels=names,widths=0.5,patch_artist=True)
for patch,c in zip(bp['boxes'],['#d6604d','#4393c3']): patch.set_facecolor(c)
ax[1,1].set_ylabel('ligand center distance to nearest\nmitapivat copy after CA alignment (Å)')
ax[1,1].set_title('Allosteric-site geometry in PK-R')
for x,dd in zip([1,2],[d1,d2]):
    for v in dd: ax[1,1].plot(x+np.random.uniform(-0.05,0.05),v,'ko',ms=4)
plt.tight_layout(); plt.savefig(f'{R}/summary_figure.png',dpi=130)
print('saved', f'{R}/summary_figure.png')
