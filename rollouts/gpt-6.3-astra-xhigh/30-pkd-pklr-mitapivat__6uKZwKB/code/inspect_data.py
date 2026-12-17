from fetch import *
import pymupdf as fitz,openpyxl,re
# Data deposits: inspect only measurement file structure, not article titles, captions or conclusions.
def inspect(idx):
    suf='.pdf' if idx in (66056750,63950532) else '.xlsx'
    p=get('dataset'+str(idx)+suf,f'https://ndownloader.figshare.com/files/{idx}')
    if suf=='.pdf':
        pdf=fitz.open(p);return idx,[(q.number+1,len(q.get_images()),len(q.get_drawings()),len(re.findall(r'\b\d+\.\d+\b',q.get_text())),[k for k in ['AG-348','mitapivat','ATP','DMSO','PK activity','U/g','µM','2,3-DPG','NADH','PEP','PKR'] if k.lower() in q.get_text().lower()]) for q in pdf]
    x=openpyxl.load_workbook(p,read_only=True);return idx,[(s.title[:20],s.max_row,s.max_column,[str(v)[:24] for v in next(s.values)[:7]]) for s in x][:10]
if __name__=='__main__':
 for r in many(inspect,[66056750,63950532,67481293,67481287,67481290]):print(r)
