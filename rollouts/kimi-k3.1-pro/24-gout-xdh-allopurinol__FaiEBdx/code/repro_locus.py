import zipfile,csv,json
from scipy import stats
variantids={x['id']:x for x in json.load(open('/app/data/raw/ensembl_GRCh37_XDH_variants.json'))}
z=zipfile.ZipFile('/app/data/raw/GUGC_MetaAnalysis_Results_UA.csv.zip')
with z.open(z.namelist()[0]) as f:
 text=f.read().decode();h=text[:text.index('\n')];print('archive',len(text),'raw header',h);r=list(csv.DictReader(text.splitlines()))
rows=[]
for x in r:
 if x['MarkerName'] in variantids:
  x['position']=variantids[x['MarkerName']]['start'];x['consequence']=variantids[x['MarkerName']]['consequence_type'];x['beta']=float(x['beta']);x['se']=float(x['se']);x['p_gc']=float(x['p_gc']);rows.append(x)
rows.sort(key=lambda x:x['p_gc'])
print('URATE XDH',len(rows),'variants. Top rows below;test threshold with conservative 84-test local correction .05/84 =',.05/len(rows))
for x in rows[:12]:
 zval=x['beta']/x['se'];x['z_from_summary']=zval;x['two_sided_p']=float(2*stats.norm.sf(abs(zval)));print({k:x[k] for k in ['MarkerName','position','consequence','A1','A2','n_total','beta','se','p_gc','z_from_summary','two_sided_p']})
print('Missense variants:')
for x in rows:
 if x['consequence']=='missense_variant':print(x)
with open('/app/analysis/tables/urate_XDH_final.json','w') as f:json.dump(rows,f,indent=2)
with open('/app/analysis/tables/urate_XDH_final.tsv','w') as f:
 fields=list(rows[0].keys());w=csv.DictWriter(f,fields,delimiter='\t');w.writeheader();w.writerows(rows)
# Validated UKB gout region, exact gene plus500kb, GRCh38
v=list(csv.DictReader(open('/app/analysis/tables/gout_GCST90077877_XDH.tsv'),delimiter='\t'))
covered=[x for x in v if 31084320<=int(x['base_pair_location'])<=31664756]
gene=[x for x in covered if 31334320<=int(x['base_pair_location'])<=31414756]
print('Gout gene-window variants in UKB exome',len(covered),'inside gene body',len(gene),'none P survived',sum(float(x['p_value'])<5e-8 for x in covered),'minP',min(float(x['p_value']) for x in covered))
print('EAF>0.01 among gene+500kb',sum(float(x['effect_allele_frequency'])>0.01 for x in covered),'common P',[(x['Name'],x['odds_ratio'],x['p_value']) for x in covered if float(x['effect_allele_frequency'])>0.01])
