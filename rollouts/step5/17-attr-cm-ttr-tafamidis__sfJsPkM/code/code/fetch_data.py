import concurrent.futures
import hashlib
import json
import pathlib
import time
import urllib.request

ROOT = pathlib.Path('/app/analysis')
RAW = ROOT / 'raw'
RAW.mkdir(parents=True, exist_ok=True)


def fetch(url, destination, retries=4):
    destination = pathlib.Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and destination.stat().st_size:
        return {'url': url, 'path': str(destination), 'bytes': destination.stat().st_size,
                'sha256': hashlib.sha256(destination.read_bytes()).hexdigest(), 'cached': True}
    error = None
    for attempt in range(retries):
        try:
            request = urllib.request.Request(url, headers={'User-Agent': 'evidence-rebuild/1.0'})
            with urllib.request.urlopen(request, timeout=180) as response:
                data = response.read()
            destination.write_bytes(data)
            return {'url': url, 'path': str(destination), 'bytes': len(data),
                    'sha256': hashlib.sha256(data).hexdigest(), 'cached': False}
        except Exception as exc:
            error = repr(exc)
            time.sleep(1.5 * (attempt + 1))
    return {'url': url, 'path': str(destination), 'error': error}


def post_json(url, payload, destination):
    destination = pathlib.Path(destination)
    if destination.exists() and destination.stat().st_size:
        return {'url': url, 'path': str(destination), 'bytes': destination.stat().st_size,
                'sha256': hashlib.sha256(destination.read_bytes()).hexdigest(), 'cached': True}
    request = urllib.request.Request(
        url, data=json.dumps(payload).encode(),
        headers={'Content-Type': 'application/json', 'User-Agent': 'evidence-rebuild/1.0'})
    with urllib.request.urlopen(request, timeout=180) as response:
        data = response.read()
    pathlib.Path(destination).write_bytes(data)
    return {'url': url, 'path': str(destination), 'bytes': len(data),
            'sha256': hashlib.sha256(data).hexdigest()}


def main():
    pdb_ids = ['4TLT', '1TTA', '3TCT', '6E6Z', '4HIS', '6E72', '6E74', '6E77', '8YQD',
               '8G9R', '8GBR', '9PX9', '9BZS', '9D21', '8PKG', '8PKE', '8PKF', '9HX3', '9NNN']
    jobs = {
        'uniprot_P02766.fasta': 'https://rest.uniprot.org/uniprotkb/P02766.fasta',
        'chemcomp_3MI.cif': 'https://files.rcsb.org/ligands/download/3MI.cif',
        'chemcomp_3MI.json': 'https://data.rcsb.org/rest/v1/core/chemcomp/3MI',
        'ensembl_overlap.txt': 'https://rest.ensembl.org/overlap/region/human/18:31585000-31605000?feature=variation;content-type=application/json',
        'gtex_expr_v8_no_version.json': 'https://gtexportal.org/api/v2/expression/geneExpression?gencodeId=ENSG00000118271.9&tissueSiteDetailId=Heart_Left_Ventricle&datasetId=gtex_v8&itemsPerPage=10000',
        'gtex_samples_lv_v8.json': 'https://gtexportal.org/api/v2/dataset/sample?tissueSiteDetailId=Heart_Left_Ventricle&datasetId=gtex_v8&itemsPerPage=10000&sortBy=sampleId&sortDirection=asc',
        'pride_PXD058715_report.xlsx': 'https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/01/PXD058715/P23001_158samp_kj6_Report_2.xls.xlsx',
        'pride_PXD058715_metadata.xlsx': 'https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/01/PXD058715/Sample-MetaData.xlsx',
        'pride_PXD071902_V30M.xlsx': 'https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/12/PXD071902/v30m-ppr_TTR.xlsx',
        'pride_PXD071902_WT.xlsx': 'https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/12/PXD071902/wt-ppr_final_TTR.xlsx',
        'pride_PXD071902_V122I.xlsx': 'https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/12/PXD071902/v122i-ppr_TTR.xlsx',
    }
    jobs.update({f'pdb_{pdb_id}.cif': f'https://files.rcsb.org/download/{pdb_id}.cif'
                 for pdb_id in pdb_ids})
    manifest = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
        futures = {pool.submit(fetch, url, RAW / name): name for name, url in jobs.items()}
        for future in concurrent.futures.as_completed(futures):
            result = future.result()
            print(futures[future], result)
            manifest.append(result)

    joint_query = '''query { gene(gene_id: "ENSG00000118271", reference_genome: GRCh38) {
      variants(dataset: gnomad_r4) { variant_id
        joint { ac an populations { id ac an } } } } }'''
    manifest.append(post_json('https://gnomad.broadinstitute.org/api', {'query': joint_query},
                              RAW / 'gnomad_joint.json'))
    gnomad = json.loads((RAW / 'gnomad_joint.json').read_text())['data']['gene']['variants']
    query = '''query { gene(gene_id: "ENSG00000118271", reference_genome: GRCh38) {
      variants(dataset: gnomad_r4) { variant_id pos ref alt
        exome { ac an af populations { id ac an } }
        genome { ac an af populations { id ac an } }
        consequence } } }'''
    manifest.append(post_json('https://gnomad.broadinstitute.org/api', {'query': query},
                              RAW / 'gnomad_populations.json'))
    print('gnomAD populations saved', len(gnomad))

    vep_variants = []
    for variant in gnomad:
        chromosome, position, ref, alt = variant['variant_id'].split('-')
        vep_variants.append(f'{chromosome} {position} . {ref} {alt} . . .')
    for start in range(0, len(vep_variants), 200):
        payload = {
            'variants': vep_variants[start:start + 200],
            'hgvs': 1, 'canonical': 1, 'mane': 1, 'numbers': 1,
            'protein': 1, 'sift': 'p', 'polyphen': 'p', 'check_existing': 1,
        }
        result = post_json('https://rest.ensembl.org/vep/homo_sapiens/region', payload,
                           RAW / f'vep_gnomad_{start // 200}.json')
        print('VEP', start, result)
        manifest.append(result)

    overlap = json.loads((RAW / 'ensembl_overlap.txt').read_text())
    clinvar_variants = []
    for item in overlap:
        if not item.get('clinical_significance'):
            continue
        alleles = item.get('alleles', [])
        if len(alleles) < 2:
            continue
        for alt in alleles[1:]:
            clinvar_variants.append(
                f"{item['seq_region_name']} {item['start']} {item['id']} {alleles[0]} {alt} . . .")
    for start in range(0, len(clinvar_variants), 100):
        payload = {
            'variants': clinvar_variants[start:start + 100],
            'hgvs': 1, 'canonical': 1, 'mane': 1, 'numbers': 1,
            'protein': 1, 'sift': 'p', 'polyphen': 'p', 'check_existing': 1,
        }
        result = post_json('https://rest.ensembl.org/vep/homo_sapiens/region', payload,
                           RAW / f'vep_clinvar_{start // 100}.json')
        print('ClinVar VEP', start, result)
        manifest.append(result)

    (ROOT / 'fetch_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')


if __name__ == '__main__':
    main()
