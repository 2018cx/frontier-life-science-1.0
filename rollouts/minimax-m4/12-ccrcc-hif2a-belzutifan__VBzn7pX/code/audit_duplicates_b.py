#!/usr/bin/env python3
from openpyxl import load_workbook
from collections import defaultdict
p='/app/analysis/workbooks/JCI204613.sdval.xlsx'; wb=load_workbook(p,data_only=True); seen=defaultdict(list)
for ws in wb.worksheets:
 for row in ws.iter_rows():
  for c in row:
   if not isinstance(c.value,(int,float)): continue
   try: a=row[c.column]; b=row[c.column+1]
   except IndexError: continue
   if isinstance(a.value,(int,float)) and isinstance(b.value,(int,float)):
    seen[(float(c.value),float(a.value),float(b.value))].append((ws.title,c.row,c.column))
for vec,locs in sorted(seen.items(),key=lambda kv:(-len(kv[1]),kv[0])):
 if len(locs)>1:
  print(vec)
  for x in locs: print('   ',x)
