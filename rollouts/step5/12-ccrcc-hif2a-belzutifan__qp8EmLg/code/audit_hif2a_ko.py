from openpyxl import load_workbook
from pathlib import Path
import statistics
wb=load_workbook('/app/analysis/workbook_B.xlsx',data_only=True)
ws=wb['Fig S1B']
rows=[]
for r in range(16,22):
    donor=ws.cell(r,2).value
    nt=[float(ws.cell(r,c).value) for c in range(4,7)]
    ko=[float(ws.cell(r,c).value) for c in range(8,11)]
    rows.append((donor,statistics.mean(nt),statistics.mean(ko),statistics.mean(ko)/statistics.mean(nt)))
lines=['Workbook B Fig S1B HIF-2A non-targeting vs HIF-2A KO (human T-cell samples)']
for donor,nt,ko,ratio in rows:
    lines.append(f'{donor}: non-targeting mean={nt:.6f}; KO mean={ko:.6f}; KO/non-targeting={ratio:.6f}')
lines.append(f'Mean donor-level KO/non-targeting ratio={statistics.mean(x[3] for x in rows):.6f}; range={min(x[3] for x in rows):.6f}-{max(x[3] for x in rows):.6f}')
Path('/app/analysis/hif2a_ko_audit.txt').write_text('\n'.join(lines)+'\n')
print('\n'.join(lines))
