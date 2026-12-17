from pathlib import Path
import requests, concurrent.futures as cf, hashlib, time, os, sys

os.chdir(Path(__file__).resolve().parent)
raw = Path("raw")
raw.mkdir(exist_ok=True)
pr = "https://ftp.ebi.ac.uk/pride-archive/2017/12/PXD005336/"
files = {s: pr + s for s in ["File_Mapping.xlsx"]}
for (
    s
) in """GSE207981_raw_counts_table.txt.gz GSE206996_Count.files.txt.gz GSE178699_covid_screens_readCounts.txt.gz GSE335103_H23_Raw_read_counts_matrix.txt.gz GSE335103_HEK293T_Raw_read_counts_matrix.txt.gz GSE177537_hek_ko_1_reads.tsv.gz GSE197962_sgRNA_counts.txt.gz GSE237122_IGROV1-Brunello-CRISPR.tsv.gz GSE162038_all.count.txt.gz GSE158298_RAW.tar GSE177543_hek_ko_2_reads.tsv.gz GSE175666_Calu3_KO_Hsu_v1.xlsx GSE175666_A549_Brunello_Zhang.xlsx GSE240991_RAW.tar GSE175666_Huh7_Brunello_Daelemans_v2.xlsx""".split():
    files[s] = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{s[:6]}nnn/{s[:9]}/suppl/{s}"
files.update(
    {
        "AAK1.fa": "https://rest.uniprot.org/uniprotkb/Q2M2I8.fasta",
        "baricitinib.sdf": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/44205240/SDF",
        "pdb.json": "https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/Q2M2I8",
    }
)
for p in "5L4Q 5TE0 4WSQ 8GMD 8GMC 9QB5".split():
    files[p + ".pdb"] = "https://files.rcsb.org/download/" + p + ".pdb"
for l in "LKB XIN KSA YFV ZRR F7I".split():
    files[l + ".sdf"] = f"https://files.rcsb.org/ligands/download/{l}_ideal.sdf"


def fetch(kv):
    s, u = kv
    out = raw / s
    for j in range(3):
        try:
            if not out.exists():
                with requests.get(u, timeout=100, stream=True) as r:
                    r.raise_for_status()
                    assert r.status_code == 200
                    with open(str(out) + ".tmp", "wb") as w:
                        for c in r.iter_content(1024 * 128):
                            w.write(c)
                    assert (
                        not open(str(out) + ".tmp", "rb")
                        .read(20)
                        .lower()
                        .startswith(b"<!doctype")
                    )
                    os.rename(str(out) + ".tmp", out)
            digest = hashlib.file_digest(open(out, "rb"), "sha256").hexdigest()
            print(s, out.stat().st_size, digest[:12], flush=True)
            return f"{s}\t{u}\t{out.stat().st_size}\t{digest}"
        except Exception as e:
            print(s, str(e)[:120], flush=True)
            time.sleep(1)
    return f"{s}\t{u}\tfailed"


if __name__ == "__main__":
    with cf.ThreadPoolExecutor(6) as pool:
        rows = list(pool.map(fetch, files.items()))
    Path("sources.tsv").write_text(
        "file\turl\tbytes\tsha256\n" + "\n".join(rows) + "\n"
    )
