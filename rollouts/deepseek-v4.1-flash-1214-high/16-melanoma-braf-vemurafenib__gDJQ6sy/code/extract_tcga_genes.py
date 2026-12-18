import tarfile,csv
wanted=set('BRAF RAF1 ARAF MAP2K1 MAP2K2 MAPK1 MAPK3 NRAS KRAS HRAS NF1 SOS1 GRB2 PTPN11 DUSP4 DUSP6 SPRY2 SPRY4 ETV4 ETV5 PHLDA1 FOSL1 CCND1 MYC EPHA2 CDKN1A ACTB GAPDH B2M RPLP0 PPIA IL1B COL1A1 MELK POLR2A'.split())
out='/app/analysis/tcga_skcm_selected_genes.tsv'
with tarfile.open('/app/analysis/tcga_skcm_rna.tar.gz','r:gz') as t:
 m=[m for m in t.getmembers() if m.name.endswith('data.txt')][0]; f=t.extractfile(m)
 with open(out,'wb') as w:
  for line in f:
   gene=line.split(b'|',1)[0].decode('ascii','ignore')
   if line.startswith(b'Hybridization REF') or line.startswith(b'gene_id\t') or gene in wanted:
    w.write(line)
print('wrote',out)
