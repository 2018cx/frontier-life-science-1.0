import dns_patch, requests, sys, os, gzip
for acc in sys.argv[1:]:
    stem=acc[:-3]
    url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{stem}nnn/{acc}/soft/{acc}_family.soft.gz'
    out=f'/app/analysis/data/{acc}_family.soft.gz'
    r=requests.get(url,timeout=120)
    print(acc,url,r.status_code,len(r.content))
    if r.ok:
        open(out,'wb').write(r.content)
        text=gzip.decompress(r.content).decode('utf-8','replace')
        open(out[:-3],'w').write(text)
        for line in text.splitlines():
            if line.startswith(('!Series_title','!Series_summary','!Series_overall_design','!Series_sample_id','!Sample_title','!Sample_source_name_ch1','!Sample_characteristics_ch1','!Sample_supplementary_file','!Sample_relation','!Sample_library_strategy','!Sample_instrument_model')):
                print(line)
