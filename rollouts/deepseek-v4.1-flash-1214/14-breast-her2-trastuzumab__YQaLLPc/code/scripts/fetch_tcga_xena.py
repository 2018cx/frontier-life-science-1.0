import sys,json,math
sys.path.insert(0,'/app/analysis/scripts');import net
sys.path.insert(0,'/tmp/xena2');import xenaPython.xenaQuery as xq
host='https://gdc.xenahubs.net'
datasets=['TCGA-BRCA.star_counts.tsv','TCGA-BRCA.star_tpm.tsv','TCGA-BRCA.gene-level_ascat2.tsv','TCGA-BRCA.gene-level_ascat3.tsv','TCGA-BRCA.clinical.tsv']
allout={}
for d in datasets:
    sam=xq.dataset_samples(host,d)
    if 'clinical' in d:
        fields=['sampleID','_PATIENT','technical_type','sample_type','gender','age_at_index','er_status_by_ihc','pr_status_by_ihc','her2_status_by_ihc','her2_status_by_fish','subtype_Selected','ajcc_pathologic_tumor_stage','vital_status']
        use=[f for f in fields if f in xq.dataset_field(host,d)]
        # query sparse field values
        vals={}
        for f in use:
            q='(map :value (query {:select [:value] :from [:dataset] :join [:field [:= :dataset.id :dataset_id] :code [:= :field.id :field_id]] :where [:and [:= :dataset.name %s] [:= :field.name %s]]}))' % (xq.quote(d),xq.quote(f))
            vals[f]=json.loads(xq.post(host,q))
        allout[d]={'fields':use,'columns':vals}
        print(d,len(sam),'fields',use)
    else:
        genes=['ERBB2']
        gv=xq.dataset_gene_values(host,d,sam,genes)
        allout[d]={'samples':sam,'genes':genes,'values':gv}
        print(d,len(sam),'values shape',len(gv), [len(z) for z in gv], 'nonnull',sum(v is not None for z in gv for v in z))
open('/app/analysis/derived/tcga_xena_raw.json','w').write(json.dumps(allout))
