from pathlib import Path
import requests,json,pandas as pd
from Bio import SeqIO
ROOT=Path('/app');raw=ROOT/'data/raw'
for acc,name in [('P30613-2','P30613_isoform_L.fasta'),('P14618','P14618_PKM.fasta')]:
 url=f'https://rest.uniprot.org/uniprotkb/{acc}.fasta'
 if not (raw/'uniprot'/name).exists():
  r=requests.get(url,timeout=90);print(name,r.status_code,len(r.content));r.raise_for_status();(raw/'uniprot'/name).write_bytes(r.content)
rseq=json.loads((raw/'ensembl/PKLR_canonical_protein.json').read_text())['seq']
lseq=SeqIO.read(raw/'uniprot/P30613_isoform_L.fasta','fasta')
mseq=SeqIO.read(raw/'uniprot/P14618_PKM.fasta','fasta')
print('reference lengths R',len(rseq),'L',len(lseq.seq),'PKM',len(mseq.seq))
assert len(rseq)==574 and len(str(lseq.seq))==543 and len(str(mseq.seq))==531
pept=pd.read_csv(ROOT/'analysis/tables/erythrocyte_proteome_PKLR_peptides.csv')
pept['in_R_canonical']=pept.Sequence.apply(rseq.__contains__)
pept['in_L_isoform']=pept.Sequence.apply(str(lseq.seq).__contains__)
pept['in_PKM']=pept.Sequence.apply(str(mseq.seq).__contains__)
pept['N_terminal_R_signature']=pept.Sequence.apply(lambda s:s in rseq[:44])
print('count',len(pept),'unique_groups',sum(pept['Unique (Groups)']=='yes'),'unique_proteins',sum(pept['Unique (Proteins)']=='yes'))
print(pept[['Sequence','Unique (Groups)','Unique (Proteins)','in_R_canonical','in_L_isoform','in_PKM','N_terminal_R_signature']].to_string(index=False))
print('PEPTIDE_ASSIGNMENT all',len(pept),'R_only_total',sum(~pept.in_L_isoform),'R_only_not_L_or_PKM',sum(~pept.in_L_isoform&~pept.in_PKM),'R_Nterm_signature',sum(pept.N_terminal_R_signature),'unique_group_R_specific',sum((pept['Unique (Groups)']=='yes')&~pept.in_L_isoform))
print('high_conf_R_specific',pept[(~pept.in_L_isoform)&(~pept.in_PKM)][['Sequence','PEP','Score','Unique (Groups)','Unique (Proteins)','N_terminal_R_signature']].to_dict('records'))
pept.to_csv(ROOT/'analysis/tables/erythrocyte_proteome_PKLR_peptides_isoform_verification.csv',index=False)
