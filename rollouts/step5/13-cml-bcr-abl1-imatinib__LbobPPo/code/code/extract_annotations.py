import csv
import pathlib
import sqlite3

ROOT = pathlib.Path('/app/analysis/data/annotation')
OUT = pathlib.Path('/app/analysis/data/annotation')
ORG = ROOT / 'org.Hs.eg.db_3.20.0/org.Hs.eg.db/inst/extdata/org.Hs.eg.sqlite'

PLATFORMS = {
    'hgu133plus2': ROOT / 'hgu133plus2.db_3.13.0/hgu133plus2.db/inst/extdata/hgu133plus2.sqlite',
    'hgu133a': ROOT / 'hgu133a.db_3.13.0/hgu133a.db/inst/extdata/hgu133a.sqlite',
}

org = sqlite3.connect(ORG)
for platform, database in PLATFORMS.items():
    con = sqlite3.connect(database)
    con.execute('ATTACH DATABASE ? AS org', (str(ORG),))
    rows = con.execute('''
        SELECT p.probe_id, g.gene_id, gi.symbol
        FROM probes AS p
        JOIN org.genes AS g ON p.gene_id = g.gene_id
        JOIN org.gene_info AS gi ON g._id = gi._id
        ORDER BY p.probe_id
    ''').fetchall()
    target = OUT / f'{platform}_probe_symbol.csv'
    with target.open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['probe_id', 'entrez_id', 'symbol'])
        writer.writerows(rows)
    print(platform, len(rows), target)
    con.close()
org.close()
