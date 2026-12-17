"""Small files otherwise fetched individually. Run from /app/analysis."""

from get import *

base = "https://ftp.ncbi.nlm.nih.gov/geo/series/"
files = {
    "acly.fa": "https://rest.uniprot.org/uniprotkb/P53396.fasta",
    "acly.cds": "https://rest.ensembl.org/sequence/id/ENST00000352035?type=cds;content-type=text/plain",
    "cds.json": "https://rest.ensembl.org/overlap/region/human/17:41866916-41930551?feature=cds;content-type=application/json",
    "genes.json": "https://rest.ensembl.org/overlap/region/human/17:41500000-42300000?feature=gene;content-type=application/json",
    "chain.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz",
    "panel.txt": "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel",
    "cad.yaml": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132314/harmonised/GCST90132314.h.tsv.gz-meta.yaml",
    "253091.txt.gz": base + "GSE253nnn/GSE253091/suppl/GSE253091_gene_count.txt.gz",
    "ms.zip": "https://www.proteinatlas.org/download/tsv/ms_tissue_sample_data.tsv.zip",
    "ihc.zip": "https://www.proteinatlas.org/download/tsv/normal_ihc_data.tsv.zip",
    "pair.sdf": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/10472693,87642/record/SDF?record_type=2d",
}
for c in ["W1K", "ACO", "COA", "Q5B"]:
    files[c + ".cif"] = "https://files.rcsb.org/ligands/download/" + c + ".cif"
for t in ["CASMC", "PASMC"]:
    files[t.lower() + ".gz"] = (
        base
        + "GSE254nnn/GSE254952/suppl/GSE254952_Normalized_counts_"
        + t
        + "_siACLY.csv.gz"
    )
if __name__ == "__main__":
    (R / "input_urls.json").write_text(json.dumps(files, indent=2))
    jobs(lambda k: get(files[k], R / k), files)
    if not (R / "mw_methods.json").exists():
        s = json.loads(
            get(
                "https://www.metabolomicsworkbench.org/rest/study/study_id/ST003376/mwtab"
            )
        )[0]
        (R / "mw_methods.json").write_text(
            json.dumps(
                {
                    k: v
                    for k, v in s.items()
                    if k
                    in ("TREATMENT", "MS", "CHROMATOGRAPHY", "SAMPLEPREP", "COLLECTION")
                },
                indent=2,
            )
        )
