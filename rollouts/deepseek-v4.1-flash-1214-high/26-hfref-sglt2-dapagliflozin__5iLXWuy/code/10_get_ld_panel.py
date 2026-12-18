import pysam
u='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL/ALL.chr16.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz'
v=pysam.VariantFile(u)
n=0
with pysam.VariantFile('/app/analysis/out/1kgp_chr16_SLC5A2_region.vcf.gz','wz',header=v.header) as out:
 for rec in v.fetch('16',31383122,31590769):
  n+=1
  if rec.id or True: out.write(rec)
print('records',n)
