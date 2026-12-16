#!/usr/bin/env python3
from html.parser import HTMLParser
import sys,re
class P(HTMLParser):
 def __init__(self):
  super().__init__(); self.tables=[]; self.stack=[]; self.row=None; self.cell=None
 def handle_starttag(self,tag,attrs):
  if tag=='table': self.stack.append([])
  elif tag=='tr' and self.stack: self.row=[]
  elif tag in ('td','th') and self.row is not None: self.cell=[]
  elif tag=='br' and self.cell is not None: self.cell.append(' ')
 def handle_data(self,d):
  if self.cell is not None: self.cell.append(d)
 def handle_endtag(self,tag):
  if tag in ('td','th') and self.cell is not None:
   self.row.append(re.sub(r'\s+',' ',' '.join(self.cell)).strip()); self.cell=None
  elif tag=='tr' and self.row is not None:
   if self.row:self.stack[-1].append(self.row)
   self.row=None
  elif tag=='table' and self.stack:
   self.tables.append(self.stack.pop())
p=P(); p.feed(open(sys.argv[1],encoding='utf-8').read())
for i,t in enumerate(p.tables):
 print(f'### TABLE {i} rows={len(t)} maxcols={max(map(len,t),default=0)}')
 for r in t[:12]: print(' | '.join(r))
