from pathlib import Path
import numpy as np
from openpyxl import load_workbook
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
wb = load_workbook(root / 'JCI201639.sdval.xlsx', data_only=True)
fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
ax = axes[0]
ws = wb['Figure 1']
for row, model in [(3, '786-O'), (4, 'A498'), (5, 'HKC8')]:
    x = [3, 4, 5].index(row) * 2
    for j, (cols, color) in enumerate([(range(2, 5), '#9aa5b1'), (range(5, 8), '#277da1')]):
        values = np.array([ws.cell(row, c).value for c in cols])
        ax.bar(x + j * .85, values.mean(), width=.75,
               color=color, label='sgCtrl' if j == 0 and row == 3 else
               'THOC2 sg1' if row == 3 else None)
        ax.errorbar(x + j * .85, values.mean(), yerr=values.std(ddof=1),
                    fmt='none', color='black', capsize=3, lw=1)
        ax.scatter(np.full(3, x + j * .85), values, color='black', s=9, zorder=3)
ax.set_xticks([.4, 2.4, 4.4], ['786-O', 'A498', 'HKC8\n(reference arm)'])
ax.set_ylabel('Workbook-normalized value')
ax.set_title('Growth contrast (mean ± SD; dots = values)')
ax.legend(frameon=False)
ax.spines[['top', 'right']].set_visible(False)

ax = axes[1]
for row in [9, 10, 11, 12]:
    x = (row - 9) * 2
    ev = np.array([ws.cell(row, c).value for c in range(2, 5)])
    wt = np.array([ws.cell(row, c).value for c in range(5, 8)])
    ax.bar(x, ev.mean(), width=.75, color='#9aa5b1',
           label='CRISPR + EV' if row == 9 else None)
    ax.bar(x + .8, wt.mean(), width=.75, color='#e76f51',
           label='CRISPR + HIF-2α WT' if row == 9 else None)
    ax.errorbar([x, x + .8], [ev.mean(), wt.mean()],
                yerr=[ev.std(ddof=1), wt.std(ddof=1)],
                fmt='none', color='black', capsize=3, lw=1)
ax.set_xticks([.4, 2.4, 4.4, 6.4],
              ['THOC2 sg1', 'THOC2 sg2', 'ALYREF sg1', 'ALYREF sg2'])
ax.set_ylabel('Workbook-normalized value')
ax.set_title('786-O HIF-2α rescue (mean ± SD; n = 3)')
ax.legend(frameon=False)
ax.spines[['top', 'right']].set_visible(False)
fig.text(.5, -.01, 'Exact growth units and biological replicate structure are not encoded in the workbook; inferential results are in workbook_effects.csv.',
         ha='center', fontsize=8)
fig.tight_layout()
fig.savefig(root / 'hif2a_rescue.png', dpi=200, bbox_inches='tight')
plt.close(fig)
