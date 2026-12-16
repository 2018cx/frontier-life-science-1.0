from pathlib import Path
import xml.etree.ElementTree as ET
D=Path('/app/data/raw/pride');ns='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'; ss=[''.join(si.itertext()) for si in ET.parse(D/'sharedStrings.xml').getroot().findall(ns+'si')]
def rows(path):
 for _,row in ET.iterparse(path,events=('end',)):
  if row.tag!=ns+'row':continue
  cells={}
  for c in row:
   v=c.findtext(ns+'v');
   if v is not None:cells[c.attrib['r'].rstrip('0123456789')]=ss[int(v)] if c.get('t')=='s' else float(v)
  yield int(row.attrib['r']),cells
  row.clear()
if __name__=='__main__':
 for d in sorted(D.glob('sheet*.xml')):
  print(d)
  for i,c in rows(d):
   if i<3 or any(isinstance(x,str) and ('O14744' in x or x in ['PRMT5','WDR77','Q9BQA1']) for x in c.values()): print(i,c)
