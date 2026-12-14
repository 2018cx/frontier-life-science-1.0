from openpyxl import load_workbook
from pathlib import Path
import csv
for path in sorted(Path('/app/analysis').glob('workbook_*.xlsx')):
    out = path.with_suffix('.cells.tsv')
    wb = load_workbook(path, data_only=True)
    with out.open('w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['workbook','sheet','cell','row','column','value'])
        for ws in wb.worksheets:
            for row in ws.iter_rows():
                for cell in row:
                    if cell.value is not None:
                        writer.writerow([path.name,ws.title,cell.coordinate,cell.row,cell.column,cell.value])
    print(out)
