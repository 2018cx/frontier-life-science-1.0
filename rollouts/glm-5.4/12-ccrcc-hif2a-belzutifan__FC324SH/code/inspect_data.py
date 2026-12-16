from openpyxl import load_workbook
from collections import defaultdict
import numpy as np
for fn in ['/app/data/raw/JCI201639.sdval.xlsx','/app/data/raw/JCI204613.sdval.xlsx']:
 wb=load_workbook(fn,data_only=True)
 groups=defaultdict(list)
 for ws in wb.worksheets:
  for ri,row in enumerate(ws.iter_rows(values_only=True),1):
   nums=[(ci,v) for ci,v in enumerate(row,1) if isinstance(v,(int,float))]
   # hash every consecutive numeric triple in row
   for start in range(len(nums)-2):
    if nums[start+1][0]==nums[start][0]+1 and nums[start+2][0]==nums[start][0]+2:
     trip=tuple(round(nums[start+j][1],10) for j in range(3))
     groups[trip].append((ws.title,ri,nums[start][0]))
 print('\n',fn)
 for trip,loc in groups.items():
  if len(loc)>1:
   print(trip,loc)
