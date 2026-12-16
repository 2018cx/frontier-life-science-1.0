import sqlite3,struct,pandas as pd,numpy as np,json
f='/app/data/raw/pride/PXD027961/TMT_WTTA.pdResult';con=sqlite3.connect(f)
row=con.execute("select Accession,Description,Coverage,PsmCount,PeptideGroupCount,UniquePeptidesCount,Abundances,AbundancesNormalized,AbundancesScaled,FoundinSamples from TargetProteins where Accession='P02766'").fetchone()
def dec(b):
 if b is None:return []
 return [struct.unpack('<d',b[i:i+8])[0] for i in range(0,len(b),9)]
channels=['126','127N','127C','128N','128C','129N','129C','130N','130C','131']
out=pd.DataFrame({'channel':channels,'raw_abundance':dec(row[6]),'normalized_abundance':dec(row[7]),'scaled_abundance':dec(row[8])})
out.to_csv('/app/analysis/tables/PXD027961_TTR_TMT_channels.tsv',sep='\t',index=False)
print('TTR',row[:6]);print(out.to_string(index=False));print('foundinSamples',row[9])
# sample metadata available in analysis definition
xml=con.execute('select * from AnalysisDefinition').fetchone()[1]
open('/app/analysis/tables/PXD027961_analysis_definition.xml','w').write(xml)
print('has group labels?', any(x in xml.lower() for x in ['healthy','wtta','control','patient']))
