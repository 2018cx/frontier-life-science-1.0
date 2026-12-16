from pathlib import Path
import openpyxl, re, json
terms=re.compile(r'(hif.?2|epas1|pt2977|belz|pt2399|sg|shrna|kras|vhl|tumor|volume|drug|compound|affinity|binding|kd|nm)',re.I)
for p in sorted(Path('/app/analysis/data').glob('*.xlsx')):
    print('\nFILE',p.name)
    wb=openpyxl.load_workbook(p,data_only=True,read_only=True)
    for ws in wb.worksheets:
        hits=[]
        for row in ws.iter_rows():
            for c in row:
                if c.value is not None and terms.search(str(c.value)):
                    hits.append(f'{c.coordinate}={str(c.value)[:100]}')
        if hits:
            print(f'{ws.title!r} ({ws.max_row}x{ws.max_column}): '+ ' | '.join(hits[:12]))
