import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
T='/app/analysis/tables/'; F='/app/analysis/figures/'
conf=json.load(open(T+'structure_conformation.json')); off=json.load(open(T+'offtarget_structures.json'))
# Fig 1: DFG geometry
fig,ax=plt.subplots(1,2,figsize=(11,4.2))
abl=[r for r in conf['dfg'] if r['entry'] in ('1IEP','1OPJ','2HYY','3K5V')]; ref=[r for r in conf['dfg'] if r['entry']=='2GQG']
for r in abl: ax[0].scatter(r['phe_ring_centroid_to_his_ring_centroid'], r['chi1_dfg_asp'], c='tab:red', s=45)
for r in off: ax[0].scatter(r['phe_his_centroid'], r['chi1_dfg_asp'], c='tab:orange', marker='^', s=45)
for r in ref: ax[0].scatter(r['phe_ring_centroid_to_his_ring_centroid'], r['chi1_dfg_asp'], c='tab:blue', marker='s', s=55)
ax[0].set_xlabel('DFG-Phe ring centroid to catalytic-His ring centroid (Å)'); ax[0].set_ylabel('DFG-Asp χ1 (deg)')
ax[0].set_title('DFG geometry'); ax[0].grid(alpha=.3); ax[0].set_ylim(-185,-140)
from matplotlib.lines import Line2D
ax[0].legend(handles=[Line2D([],[],ls='',marker='o',c='tab:red',label='ABL1 + imatinib (4 entries, 10 chains)'),
                      Line2D([],[],ls='',marker='^',c='tab:orange',label='other kinases + imatinib'),
                      Line2D([],[],ls='',marker='s',c='tab:blue',label='ABL1 + PD173955 (2GQG)')], fontsize=8)
labels=[f"{r['entry']}{r['chain']}" for r in conf['burial']]
ax[1].barh(range(len(labels)), [r['buried_fraction']*100 for r in conf['burial']], color='tab:red')
ax[1].set_yticks(range(len(labels))); ax[1].set_yticklabels(labels, fontsize=8); ax[1].invert_yaxis()
ax[1].set_xlabel('% of imatinib solvent-accessible surface buried'); ax[1].set_xlim(0,100); ax[1].grid(alpha=.3, axis='x')
ax[1].set_title('Ligand burial in ABL1 complexes')
plt.tight_layout(); plt.savefig(F+'fig1_structure_dfg_burial.png', dpi=150)
# Fig 2: fusion scans
for tag in ['ENCSR000AEP','ENCSR000AEQ']:
    d=json.load(open(T+f'fusion_scan_{tag}.json'))
    fig,ax=plt.subplots(1,2,figsize=(11,3.8), gridspec_kw={'width_ratios':[1,2]})
    j={k:v for k,v in d['junction_reads'].items() if not k.endswith('|rc')}
    names=sorted(j); ax[0].bar(range(len(names)), [j[k]+j.get(k+'|rc',0) for k in names], color='tab:red')
    ax[0].set_xticks(range(len(names))); ax[0].set_xticklabels([n.replace('J_BCRex','bcr_ex').replace('_ABL1ex2','->abl1_ex2').replace('SHAM_','sham_').replace('Jrecip_','recip_') for n in names], rotation=90, fontsize=6)
    ax[0].set_ylabel('reads with exact junction 24-mer'); ax[0].set_title(f'{tag}: junction reads / {d["n_reads"]/1e6:.1f}M reads')
    b=[d['exon_reads'].get(f'BCR_ex{i}',0)/d['n_reads']*1e6 for i in range(1,24)]; a=[d['exon_reads'].get(f'ABL1_ex{i}',0)/d['n_reads']*1e6 for i in range(1,12)]
    ax[1].bar(range(1,24), b, color=['tab:blue' if i<=14 else 'lightsteelblue' for i in range(1,24)], label='BCR exons')
    ax[1].bar(range(1,12), a, color='tab:green', alpha=.7, label='ABL1 exons')
    ax[1].set_xlabel('exon index'); ax[1].set_ylabel('reads per million'); ax[1].set_title('reads containing exon-internal 24-mers'); ax[1].legend(fontsize=8)
    plt.tight_layout(); plt.savefig(F+f'fig2_fusion_{tag}.png', dpi=150)
print('ok')
