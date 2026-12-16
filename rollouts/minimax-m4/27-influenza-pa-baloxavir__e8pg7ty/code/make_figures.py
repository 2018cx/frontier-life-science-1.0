import pandas as pd,numpy as np,matplotlib.pyplot as plt
# conservation
fig,axs=plt.subplots(2,1,figsize=(12,6),sharex=False)
for ax,t,metal,pocket in [(axs[0],'A',[41,80,108,119],[20,21,24,26,34,37,38,41,80,108,119,120,130,134]),(axs[1],'B',[41,81,109,120],[20,21,24,26,34,37,38,41,81,85,109,120,121,131,135])]:
 d=pd.read_csv(f'ncbi/pa_conservation_{t}.tsv',sep='\t')
 ax.plot(d.position,d.entropy_bits,color='#444444',lw=1)
 ax.scatter(d[d.position.isin(pocket)].position,d[d.position.isin(pocket)].entropy_bits,s=18,color='#2b8cbe',label='baloxavir-contact residue')
 ax.scatter(d[d.position.isin(metal)].position,d[d.position.isin(metal)].entropy_bits,s=30,color='#d7301f',marker='^',label='side-chain metal ligand')
 ax.set_ylabel(f'Influenza {t} entropy (bits)');ax.set_xlim(1,198);ax.set_ylim(bottom=-0.02);ax.legend(frameon=False,loc='upper right',fontsize=8)
axs[1].set_xlabel('PA reference position');fig.suptitle('PA N-terminal conservation from unique full-length sequences');fig.tight_layout();fig.savefig('figures/pa_conservation.png',dpi=180);plt.close(fig)
# controlled I38
x=pd.read_csv('ena/PRJNA1416403/i38_sample_counts.tsv',sep='\t')
order=['Control','Oseltamivir','Favipiravir','Amantadine','Baloxavir'];colors={'Control':'#999999','Oseltamivir':'#74a9cf','Favipiravir':'#fd8d3c','Amantadine':'#74c476','Baloxavir':'#cb181d'}
fig,ax=plt.subplots(figsize=(10,4.5));rng=np.random.default_rng(2)
for i,drug in enumerate(order):
 g=x[x.drug==drug]
 jitter=rng.uniform(-.18,.18,len(g))
 ax.scatter(np.full(len(g),i)+jitter,g.any_fraction*100,s=38,color=colors[drug],edgecolor='black',linewidth=.3)
ax.axhline(5,color='black',ls='--',lw=.8,label='5% call threshold');ax.set_xticks(range(len(order)),order);ax.set_ylabel('I38L + I38V reads (%)');ax.set_title('PA I38 variants in H5N1-infected mice (PRJNA1416403)');ax.legend(frameon=False);fig.tight_layout();fig.savefig('figures/i38_controlled_selection.png',dpi=180);plt.close(fig)
