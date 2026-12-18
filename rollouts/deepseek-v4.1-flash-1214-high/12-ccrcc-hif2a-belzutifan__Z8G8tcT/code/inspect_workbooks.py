from openpyxl import load_workbook
from pathlib import Path
for p in sorted(Path('/app/analysis/data').glob('*.xlsx')):
    wb=load_workbook(p,data_only=False)
    print(f'FILE {p.name} sheets={wb.sheetnames}')
    for ws in wb.worksheets:
        print(f' SHEET {ws.title!r} state={ws.sheet_state} rows={ws.max_row} cols={ws.max_column}')
        for row in ws.iter_rows():
            vals=[c.value for c in row]
            if any(v is not None for v in vals): print('  ',repr(vals))
