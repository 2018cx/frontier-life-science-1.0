from openpyxl import load_workbook
from pathlib import Path
import json, zipfile
p=Path('/app/analysis/jci.insight.148841.sdd1.xlsx')
with zipfile.ZipFile(p) as z:
    print('ZIP MEMBERS')
    for n in z.namelist(): print(n)
wb=load_workbook(p, data_only=False, read_only=False)
print('\nSHEETS', wb.sheetnames)
for ws in wb.worksheets:
    formulas=[]; comments=[]; hyperlinks=[]; values=[]
    for row in ws.iter_rows():
        for c in row:
            if c.value is not None:
                values.append(c)
                if isinstance(c.value,str) and c.value.startswith('='): formulas.append((c.coordinate,c.value))
                if c.comment: comments.append((c.coordinate,c.comment.text))
                if c.hyperlink: hyperlinks.append((c.coordinate,c.hyperlink.target))
    print(f'\n### {ws.title!r}: max_row={ws.max_row} max_col={ws.max_column} nonempty={len(values)} formulas={len(formulas)} comments={len(comments)} hyperlinks={len(hyperlinks)} merged={list(ws.merged_cells.ranges)}')
    if formulas: print('FORMULAS', formulas)
    if comments: print('COMMENTS', comments)
    if hyperlinks: print('HYPERLINKS', hyperlinks)
    for row in ws.iter_rows():
        vals=[c.value for c in row]
        if any(v is not None for v in vals): print(row[0].row, repr(vals))
