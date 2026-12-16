#!/usr/bin/env python3
"""Find exactly repeated numeric replicate vectors in workbook A."""
from openpyxl import load_workbook
from pathlib import Path
from collections import defaultdict
import json
p=Path('/app/analysis/workbooks/JCI201639.sdval.xlsx')
wb=load_workbook(p,data_only=True)
seen=defaultdict(list)
for ws in wb.worksheets:
    for row in ws.iter_rows():
        # Sliding windows of three contiguous numeric cells. This catches
        # replicate triplets embedded in longer numeric rows.
        cells=[c for c in row if isinstance(c.value,(int,float))]
        for c in row:
            if not isinstance(c.value,(int,float)):
                continue
            try:
                nxt1=row[c.column]      # row is 1-based; c.column is next column
                nxt2=row[c.column+1]
            except IndexError:
                continue
            if isinstance(nxt1.value,(int,float)) and isinstance(nxt2.value,(int,float)):
                vec=(float(c.value),float(nxt1.value),float(nxt2.value))
                seen[vec].append((ws.title,c.row,c.column))
for vec,locs in sorted(seen.items(), key=lambda kv:(-len(kv[1]),kv[0])):
    if len(locs)>1:
        print(vec)
        for loc in locs: print('   ',loc)
