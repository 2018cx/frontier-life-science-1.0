import glob,os,re,json,collections,xml.etree.ElementTree as ET
RAW='/app/analysis/raw/clinvar_vcv'
# Only these genes were fetched to completion
genes=['KLKB1','SERPING1','F12','KNG1','PLG','ANGPT1','MYOF','HGF','KLK1','KLK2','F11']
PLP={'Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic','Likely pathogenic/Pathogenic'}
BEN={'Benign','Likely benign','Benign/Likely benign'}
def primary_symbol(name):
 m=re.search(r'\(([A-Za-z0-9_-]+)\)\s*:',name)
 return m.group(1).upper() if m else None
def positions_from_name(name):
 # accept three-letter or one-letter amino acid changes
 m=re.search(r'p\.(?:[A-Za-z]{3}|[A-Z])\s*(\d+)',name)
 return int(m.group(1)) if m else None
out={}; rows_detail={}
for gene in genes:
 files=sorted(glob.glob(f'{RAW}/{gene}_*.xml'))
 seen=set(); rows=[]
 for f in files:
  root=ET.parse(f).getroot()
  for va in root.findall('VariationArchive'):
   if va.attrib.get('VariationName','').split(':')[0].split('(')[-1].rstrip(')')!=gene:
    # more robust check below handles protein names/transcripts
    if primary_symbol(va.attrib.get('VariationName',''))!=gene: continue
   vid=va.attrib['VariationID']
   if vid in seen: continue
   seen.add(vid)
   name=va.attrib.get('VariationName','')
   desc=va.findtext('./ClassifiedRecord/Classifications/GermlineClassification/Description','') or ''
   mcons={x.attrib.get('Type') for x in va.findall('.//MolecularConsequence') if x.attrib.get('Type')}
   conds=[]
   for x in va.findall('./ClassifiedRecord/Classifications/GermlineClassification/ConditionList//ElementValue'):
    if x.text and x.text.strip(): conds.append(x.text.strip())
   conds=list(dict.fromkeys(conds))
   ctext=' | '.join(conds).lower()
   hae=('angioedema' in ctext or re.search(r'\bhae\b',ctext) is not None)
   # GRCh38 variant identifier for optional gnomAD join
   vcf=None
   for sl in va.findall('./ClassifiedRecord/SimpleAllele/Location/SequenceLocation'):
    if sl.attrib.get('Assembly')=='GRCh38':
     pos=sl.attrib.get('positionVCF') or sl.attrib.get('start'); ref=sl.attrib.get('referenceAlleleVCF') or sl.attrib.get('referenceAllele'); alt=sl.attrib.get('alternateAlleleVCF') or sl.attrib.get('alternateAllele')
     if pos and ref and alt: vcf=f"{sl.attrib.get('Chr')}-{pos}-{ref}-{alt}"
     break
   rows.append({'variation_id':vid,'name':name,'class':desc,'conditions':conds,'has_hae':hae,'molecular_consequences':sorted(mcons),'protein_position':positions_from_name(name),'vcf_id':vcf})
 def sumgrp(rs):
  plp=[r for r in rs if r['class'] in PLP]
  return {'total_primary':len(rs),'plp':len(plp),'p':sum(r['class']=='Pathogenic' for r in rs),'lp':sum(r['class']=='Likely pathogenic' for r in rs),'plp_combo':sum('/' in r['class'] and r['class'] in PLP for r in rs),'vus':sum(r['class']=='Uncertain significance' for r in rs),'benign_lb':sum(r['class'] in BEN for r in rs),'conflicting':sum('Conflicting' in r['class'] for r in rs),'hae_any':sum(r['has_hae'] for r in rs),'hae_plp':sum(r['has_hae'] and r['class'] in PLP for r in rs),'plp_missense':sum(r['class'] in PLP and 'missense variant' in r['molecular_consequences'] for r in rs)}
 out[gene]=sumgrp(rows); rows_detail[gene]=rows
# join KLKB1 primary variants to gnomAD v4
gn={x['variant_id']:x for x in json.load(open('/app/analysis/raw/gnomad_KLKB1_variants.json'))['data']['gene']['variants']}
for r in rows_detail['KLKB1']:
 g=gn.get(r['vcf_id'])
 r['gnomad_joint_ac']=g.get('joint',{}).get('ac') if g else None; r['gnomad_joint_an']=g.get('joint',{}).get('an') if g else None
 r['gnomad_joint_af']=(g['joint']['ac']/g['joint']['an']) if g and g.get('joint') and g['joint'].get('an') else None
kl_plp=[r for r in rows_detail['KLKB1'] if r['class'] in PLP]
epi=set(json.load(open('/app/analysis/processed/protease_specificity.json'))['interface_positions'])
summary={'gene_stats':out,'klkb1_plp':kl_plp,'klkb1_plp_matched_gnomad':sum(r['gnomad_joint_ac'] is not None for r in kl_plp),'klkb1_plp_max_joint_af':max([r['gnomad_joint_af'] for r in kl_plp if r['gnomad_joint_af'] is not None],default=None),'klkb1_plp_positions_in_antibody_epitope':sorted({r['protein_position'] for r in kl_plp if r['protein_position'] in epi}),'epitope_positions':sorted(epi),'files_parsed':{g:len(glob.glob(f'{RAW}/{g}_*.xml')) for g in genes}}
json.dump({'summary':summary,'klkb1_all_primary':rows_detail['KLKB1']},open('/app/analysis/processed/clinvar_summary.json','w'),indent=2)
for g in genes: print(g,out[g])
print('\nKLKB1 P/LP detail')
for r in kl_plp: print(r['variation_id'],r['name'],r['class'],'|',r['conditions'],'| gnomAD',r['gnomad_joint_ac'],r['gnomad_joint_an'],r['gnomad_joint_af'])
print('\nmatched',summary['klkb1_plp_matched_gnomad'],'maxAF',summary['klkb1_plp_max_joint_af'],'epitope overlap positions',summary['klkb1_plp_positions_in_antibody_epitope'])
