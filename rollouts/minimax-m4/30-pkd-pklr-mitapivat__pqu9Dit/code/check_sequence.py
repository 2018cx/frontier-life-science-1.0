#!/usr/bin/env python3
from Bio import SeqIO
from Bio.Seq import Seq
u=str(SeqIO.read('/app/data/raw/uniprot_fasta.txt','fasta').seq)
cds=open('/app/data/raw/ensembl_cds.txt').read().strip(); prot=str(Seq(cds).translate(to_stop=True)); ens=open('/app/data/raw/ensembl_protein.txt').read().strip()
print('UNIPROT_LEN',len(u)); print('ENSEMBL_CDS_LEN',len(cds)); print('TRANSLATED_LEN',len(prot)); print('ENSEMBL_PROTEIN_LEN',len(ens)); print('UNIPROT_EQUAL_TRANSLATION',u==prot); print('UNIPROT_EQUAL_ENSEMBL',u==ens)
