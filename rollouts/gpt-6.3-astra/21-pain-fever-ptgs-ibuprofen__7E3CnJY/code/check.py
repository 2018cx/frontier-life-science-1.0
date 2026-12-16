import pandas as pd,glob,openpyxl,gzip
x=pd.read_csv('gtex.gz',sep='\t',skiprows=2,index_col=1);print(x.loc[['PTGS1','PTGS2','PTGES','PTGER3','PTGER4'],['Brain - Hypothalamus','Nerve - Tibial','Skin - Not Sun Exposed (Suprapubic)']].to_string())
for l in gzip.open('GSE38072.gz','rt'):
 if l.startswith(('!Series_overall_design','!Sample_data_processing')):print(l[:440])
for f in glob.glob('*.xlsx'):
 for w in openpyxl.load_workbook(f,read_only=True):print(w.title,w.max_row,list(next(w.values))[:21])
