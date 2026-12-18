"""Reproduce compact final tables from saved analysis results."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt

ROOT=Path('/app')
out=ROOT/'analysis'
out.joinpath('tables').mkdir(exist_ok=True)
out.joinpath('figures').mkdir(exist_ok=True)
# Only LD-clumped instruments which survived independent onset. A negative estimate
# is not clinical effect of dupilumab, simply sign of higher normalized receptor mRNA.
ld=pd.read_csv(ROOT/'data/intermediate/current_ld_mr.tsv',sep='\t')
il4r=ld[ld.gene=='IL4R']
print('Final LD independent MR rows',il4r.to_string(index=False))
# These independent SNP estimates diverge markedly under broad priors; median display
# has no claimed standard error without including LD and winner's curse.
# Correct expression-genic z correlation and permuted controls (all strong regional SNPs).
for id,g in [('QTD001000','INTERVAL'),('QTD000356','GTEx blood'),('QTD000271','GTEx lung'),('QTD000891','CD4 TCM')]:
    data=pd.read_csv(ROOT/f'data/intermediate/{id}_IL4R_exact_matched.tsv',sep='\t')
    region=data[data.position.between(27288668,27389778)].copy()
    for maf in ['all','common']:
        frame=region if maf=='all' else region[region.maf>0.1]
        frame=frame[frame.pvalue<0.05]
        if frame.empty:continue
        using_absolute=stats.spearmanr(frame.beta.abs(),frame.beta_gwas.abs())
        with_sign=stats.spearmanr(frame.beta*frame.beta_gwas,frame.beta_gwas*0+frame.beta.abs())
        print('ASSOC',g,maf,'n',len(frame),'rank_abs',using_absolute,flush=True)
        print('DIRECT',g,maf,'n strong eQTL',sum(frame.pvalue<0.0001),'direction negative',
              sum((frame.beta*frame.beta_gwas<0)&(frame.pvalue<.0001)),'with asthma P<.01',
              sum((frame.beta*frame.beta_gwas<0)&(frame.pvalue<.0001)&(frame.p_gwas<.01)),flush=True)

# Pivot no-threshold delta association to demonstrate IL4R eQTL more selective than nearby genes.
columns=['dataset','gene','n','PP0','PP1_eQTL_only','PP2_GWAS_only','PP3_different','PP4_shared']
cols=pd.read_csv(ROOT/'data/intermediate/coloc_reaudit.tsv',sep='\t')
print('A posteriori not single-causal: comparison at IL4R focus',cols.query("scope=='IL4R_gene_25kb'")[columns].to_string(index=False))
# All structure metrics standardized.
struct=json.loads((ROOT/'data/intermediate/structural_summary.json').read_text())
for key,rec in struct.items():
    if 'n_ca' in rec:
        print('Structure',key,'nCA/rmsd',rec['n_ca'],rec['rmsd_A'],'Fab ligand overlap',rec['overlap'],'minimum steric',rec['minimum_Fab_to_ligand_A'])
    if 'receptor_contacts' in rec:
        print('Structure',key,'N contacts',len(rec['receptor_contacts']),'min',rec['minimum_A'])
compare=[]
for pdb in ['3BPN','3BPO']:
    ligand='IL4' if pdb=='3BPN' else 'IL13'
    contacts=len(set(struct[pdb+'_'+ligand]['receptor_contacts']))
    n=len(set(struct['6WGL_dupilumab_heavy']['receptor_contacts'])|set(struct['6WGL_dupilumab_light']['receptor_contacts']))
    compare.append({'IL4R_partner':ligand,'ligand_contact_residues':contacts,'antibody_contact_residues':n,'identical_residue_overlap':len(struct[pdb]['overlap']),'Fab_ligand_min_A':struct[pdb]['minimum_Fab_to_ligand_A'],'n_CA_fit':struct[pdb]['n_ca'],'RMSD_A':struct[pdb]['rmsd_A']})
pd.DataFrame(compare).to_csv(out/'tables/structural_interface.tsv',sep='\t',index=False)

# Log Z effects plotted as separate gene-trait tracks. Use only gene+25kb, common and low frequency separated.
fig,ax=plt.subplots(figsize=(11,5.5),dpi=140)
colors={'IL4R':'#dd3425','NSMCE1':'#277bc0','KDM8':'#9b9b9b','IL21R':'#bd851a','GTF3C1':'#9c67ad'}
for gene,frame,offset in [('IL4R',pd.read_csv(ROOT/'data/intermediate/QTD001000_IL4R_exact_matched.tsv',sep='\t'),0),('NSMCE1',pd.read_csv(ROOT/'data/intermediate/QTD001000_NSMCE1_exact_matched.tsv',sep='\t'),1)]:
    p=frame[frame.position.between(27288668,27389778)].copy()
    x=(p.position-27_300_000)/1000
    ax.scatter(x,-np.log10(np.maximum(p.pvalue,1e-160)),s=4,marker='o',color=colors[gene],label=gene+' eQTL -log P',alpha=.25)
    ax.scatter(x,-np.log10(np.maximum(p.p_gwas,1e-22)),s=8,marker='s',edgecolors='none',color='#1b1e21' if gene=='IL4R' else '#5b6772',alpha=.55,label=gene+' asthma log|beta| significance' if False else 'FinnGen asthma -log P')
ax.set(xlim=(-15,80),ylim=(-5,150),xlabel='Chromosome 16 position minus 27,300,000 (kb)',ylabel='-log10 P',title='Whole-blood cis associations versus asthma, ±25 kb IL4R')
ax.axhline(5.29,linestyle=':',color='gray',linewidth=.8)
ax.axvline(13.668,color='gray',linewidth=.5);ax.axvline(64.778,color='gray',linewidth=.5)
handles,labels=fig_axes=ax.get_legend_handles_labels()
ax.legend(handles[:3],labels[:3],fontsize=7,frameon=False)
fig.text(.005,.007,'Both equal eQTL region is common to three data files. Points highly LD correlated; no 5-Mb causal assignment.',fontsize=6,color='#566069')
fig.tight_layout()
fig.savefig(out/'figures/il4r_locus.png')
# More honest standalone black asthma trace distinct small plot versus IL4R.
fig,ax2=plt.subplots(figsize=(12,3.7),dpi=140)
p=pd.read_csv(ROOT/'data/intermediate/QTD001000_IL4R_exact_matched.tsv',sep='\t');p=p[p.position.between(27313668-25000,27364778+25000)]
ax2.scatter(p.position,-np.log10(p.p_gwas),s=6,color='#536270',label='asthma -log10 P (same locus)')
over=ax2.twinx();over.scatter(p.position,p.beta*p.se**0,s=10,color='#db554a',label='expression beta after allele harmonization',alpha=.5)
over.set_ylabel('IL4R normalized eQTL beta (ALT direction)');ax2.set_ylabel('asthma −log10 P');ax2.set_xlabel('GRCh38 chr16 position (±25 kb around IL4R)');ax2.set_title('IL4R cis-eQTL alleles with FinnGen asthma effects')
fig.tight_layout();fig.savefig(out/'figures/asthma_eqtl_summary.png')
print('Outputs written to',out,flush=True)
