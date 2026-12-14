import os, hashlib, json, datetime
urls={
 'data/raw/pubchem/salbutamol_3d.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2083/SDF?record_type=3d',
 'data/raw/pubchem/salbutamol_props.json':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2083/property/IUPACName,CanonicalSMILES,MolecularWeight,XLogP/JSON',
 'data/raw/uniprot/P07550.fasta':'https://rest.uniprot.org/uniprotkb/P07550.fasta',
 'data/raw/uniprot/P07550.json':'https://rest.uniprot.org/uniprotkb/P07550.json',
 'data/raw/uniprot/P08588.fasta':'https://rest.uniprot.org/uniprotkb/P08588.fasta',
 'data/raw/uniprot/P08588.json':'https://rest.uniprot.org/uniprotkb/P08588.json',
 'data/raw/ensembl/ADRB2_lookup.json':'https://rest.ensembl.org/lookup/symbol/homo_sapiens/ADRB2',
 'data/raw/ensembl/ADRB1_lookup.json':'https://rest.ensembl.org/lookup/symbol/homo_sapiens/ADRB1',
 'data/raw/gtex/GTEx_v8_gene_median_tpm.gct.gz':'https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz',
 'data/raw/geo/GSE52778_FPKM.txt.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE52nnn/GSE52778/suppl/GSE52778_All_Sample_FPKM_Matrix.txt.gz',
 'data/raw/geo/GSE52778_series_matrix.txt.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE52nnn/GSE52778/matrix/GSE52778_series_matrix.txt.gz',
 'data/raw/geo/GSE58434_FPKM.txt.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE58nnn/GSE58434/suppl/GSE58434_All_Sample_FPKM_Matrix.txt.gz',
 'data/raw/geo/GSE58434_series_matrix.txt.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE58nnn/GSE58434/matrix/GSE58434_series_matrix.txt.gz',
 'data/raw/geo/GSE194125_Counts_from_Salmon.txt.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194125/suppl/GSE194125_Counts_from_Salmon.txt.gz',
 'data/raw/geo/GSE194125_Normalized_counts_from_DESeq2_model_updated.txt.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194125/suppl/GSE194125_Normalized_counts_from_DESeq2_model_updated.txt.gz',
 'data/raw/geo/GSE194125_series_matrix.txt.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194125/matrix/GSE194125_series_matrix.txt.gz',
 'data/raw/pdb/7DHI.cif.gz':'https://files.rcsb.org/download/7DHI.cif.gz',
 'data/raw/pdb/7BTS.cif.gz':'https://files.rcsb.org/download/7BTS.cif.gz',
 'data/raw/finngen/asthmain_exmore.tbi':'https://storage.googleapis.com/finngen-public-data-r10/summary_stats/finngen_R10_J10_ASTHMA_MAIN_EXMORE.gz.tbi',
 'data/raw/gnomad/adrb2_constraint.json':'https://gnomad.broadinstitute.org/api/ (GraphQL: gene ADRB2 gnomad_constraint, GRCh38)',
}
man=[]
for path,url in urls.items():
    if os.path.exists(path):
        h=hashlib.md5(open(path,'rb').read()).hexdigest()
        man.append({'path':path,'bytes':os.path.getsize(path),'md5':h,'source_url':url})
# remote-only finngen data source
man.append({'path':'REMOTE: finngen_R10_J10_ASTHMA_MAIN_EXMORE.gz (queried via tabix range, not fully downloaded)','bytes':807785797,
            'md5':None,'source_url':'https://storage.googleapis.com/finngen-public-data-r10/summary_stats/finngen_R10_J10_ASTHMA_MAIN_EXMORE.gz'})
out={'generated_utc':datetime.datetime.utcnow().isoformat()+'Z','files':man}
json.dump(out, open('/app/analysis/tables/data_manifest.json','w'), indent=1)
print(json.dumps(out, indent=1)[:1500])
