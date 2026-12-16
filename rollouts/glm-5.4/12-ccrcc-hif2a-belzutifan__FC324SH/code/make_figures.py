#!/usr/bin/env python3
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out = Path('/app/analysis')
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False,
                     'axes.spines.right': False, 'figure.dpi': 160})
fig, axes = plt.subplots(1, 3, figsize=(16, 5.2))

# A: 786-O partial rescue.
df = pd.read_csv(out / '786O_HIF2A_rescue.csv')
ax = axes[0]
labels = ['Control', 'THOC2\nsg1', 'THOC2\nsg2', 'ALYREF\nsg1', 'ALYREF\nsg2']
x = np.arange(len(df))
for i, row in df.iterrows():
    ev = np.array([float(v) for v in row.EV_values.strip('[]').split(',')])
    wt = np.array([float(v) for v in row.HIF2A_WT_values.strip('[]').split(',')])
    ax.scatter(np.full(len(ev), x[i] - .10) + np.linspace(-.035, .035, len(ev)), ev,
               color='#3572A5', s=22, zorder=3)
    ax.scatter(np.full(len(wt), x[i] + .10) + np.linspace(-.035, .035, len(wt)), wt,
               color='#D1495B', s=22, zorder=3)
    ax.plot([x[i]-.10, x[i]+.10], [row.EV_mean, row.HIF2A_WT_mean],
            color='#777777', lw=1.2, zorder=2)
    if i:
        ax.text(x[i], .91, f"{row.HIF2A_WT_over_EV:.2f}×\n{100*row.fraction_of_control_gap_restored:.1f}% gap",
                ha='center', va='top', fontsize=8)
ax.axhline(1, color='#999999', ls='--', lw=.8)
ax.set_xticks(x, labels)
ax.set_ylabel('Deposited normalized signal')
ax.set_title('A  786-O: HIF-2α add-back is partial')
ax.set_ylim(0, 1.16)
ax.scatter([], [], color='#3572A5', label='EV')
ax.scatter([], [], color='#D1495B', label='HIF-2α WT')
ax.legend(frameon=False, loc='lower left', ncol=2)

# B: Figure 6I add-back.
df = pd.read_csv(out / 'Figure6I_HIF2A_addback.csv')
ax = axes[1]
x = np.arange(len(df))
for i, row in df.iterrows():
    gfp = np.array([float(v) for v in row.GFP_values.strip('[]').split(',')])
    hif = np.array([float(v) for v in row.HIF2A_values.strip('[]').split(',')])
    ax.scatter(np.full(3, x[i]-.10) + np.linspace(-.035, .035, 3), gfp,
               color='#4B8B5A', s=22, zorder=3)
    ax.scatter(np.full(3, x[i]+.10) + np.linspace(-.035, .035, 3), hif,
               color='#D1495B', s=22, zorder=3)
    ax.plot([x[i]-.10, x[i]+.10], [row.GFP_mean, row.HIF2A_mean], color='#777777', lw=1.2)
    ax.text(x[i], 1.08, f"{row.HIF2A_over_GFP:.2f}×", ha='center', fontsize=8)
ax.axhline(1, color='#999999', ls='--', lw=.8)
ax.set_xticks(x, df.guide_background)
ax.set_ylabel('Deposited normalized signal')
ax.set_title('B  Add-back; model and guide targets absent')
ax.set_ylim(0, 1.18)
ax.scatter([], [], color='#4B8B5A', label='GFP')
ax.scatter([], [], color='#D1495B', label='HIF-2α')
ax.legend(frameon=False, loc='lower left', ncol=2)

# C: Structural contact map.
df = pd.read_csv(out / '7W80_pocket_residues.csv')
ax = axes[2]
colors = ['#D1495B' if r.resname in ('HIS', 'ASN', 'SER', 'THR', 'CYS', 'ARG')
          else '#3572A5' for _, r in df.iterrows()]
ax.vlines(df.resseq, 0, df.min_distance_A, color=colors, lw=4)
ax.scatter(df.resseq, df.min_distance_A, c=colors, s=25, zorder=3)
for res in (293, 323):
    row = df[df.resseq == res].iloc[0]
    ax.annotate(f"{row.resname}{res}\n{row.min_distance_A:.2f} Å",
                (res, row.min_distance_A), xytext=(res, 4.35),
                ha='center', fontsize=8,
                arrowprops={'arrowstyle': '-', 'color': '#555555', 'lw': .7})
ax.axhline(3.5, color='#999999', ls='--', lw=.8)
ax.set_ylim(0, 4.8)
ax.set_xlim(238, 347)
ax.set_xlabel('Mouse HIF-2α / human EPAS1 residue number')
ax.set_ylabel('Closest heavy-atom distance (Å)')
ax.set_title('C  Belzutifan pocket, PDB 7W80')

fig.tight_layout()
fig.savefig(out / 'evidence_summary.png', bbox_inches='tight')
print(out / 'evidence_summary.png')
