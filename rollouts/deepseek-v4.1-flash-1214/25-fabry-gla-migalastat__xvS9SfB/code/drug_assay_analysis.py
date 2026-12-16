import csv,json,glob,re
assays={}
# raw table for base assay uses a slightly different downloaded filename
sources={240937:'/app/analysis/pubchem_aid240937_0.raw'}
for fn in sorted(glob.glob('/app/analysis/pubchem_AID*_table.csv')):
    aid=int(re.search(r'AID(\d+)',fn).group(1)); sources[aid]=fn
for aid,fn in sources.items():
    with open(fn,newline='') as f: rows=list(csv.reader(f))
    header=rows[0]; data=rows[2:]; hit=None; stereo=[]
    for r in data:
        d=dict(zip(header,r))
        if d.get('PUBCHEM_CID')=='176077': hit=d
        if aid==240937 and d.get('PUBCHEM_CID')!='176077':
            stereo.append(d)
    assays[aid]={'compound':hit,'n_rows':len(data),'stereo_rows':stereo}
meta={
 240937:('human alpha-galactosidase A','P06280'),240897:('human beta-galactosidase','P16278'),
 36831:('human tissue alpha-L-fucosidase','P04066'),466670:('GBA1 (assay name)','not populated in AID target field'),
 466671:('human non-lysosomal glucosylceramidase GBA2','Q9HCG7'),466672:('human lysosomal alpha-glucosidase GAA','P10253'),
 243638:('human tissue alpha-L-fucosidase','P04066'),243639:('human cytosolic beta-glucosidase','Q9H227'),
 243640:('human beta-mannosidase','O00462'),243650:('human maltase-glucoamylase','O43451'),243651:('human lysosomal alpha-mannosidase','O00754')
}
for aid,(name,acc) in meta.items(): assays[aid]['target_name']=name; assays[aid]['target_accession']=acc
base=0.07; ratios=[]
for aid,a in assays.items():
    d=a['compound']; typ=d.get('Standard Type')
    try: val=float(d.get('PubChem Standard Value'))
    except: continue
    if aid in meta and aid!=240937 and typ=='IC50':
        ratios.append({'aid':aid,'target':a['target_name'],'accession':a['target_accession'],'ic50_uM':val,'ratio_vs_GLA_IC50':val/base,'validity':d.get('Data Validity Comment','')})
stereo=[]
for d in assays[240937]['stereo_rows']:
    try: val=float(d.get('PubChem Standard Value'))
    except: continue
    stereo.append({'cid':d.get('PUBCHEM_CID'),'value_uM':val,'ratio_vs_GLA_IC50':val/base,'outcome':d.get('PUBCHEM_ACTIVITY_OUTCOME'),'validity':d.get('Data Validity Comment','')})
at1000=[]
for aid in [243638,243639,243640,243650,243651]:
    d=assays[aid]['compound']
    at1000.append({'aid':aid,'target':assays[aid]['target_name'],'value':d.get('Standard Value'),'qualifier':d.get('Standard Relation'),'unit':d.get('Standard Units'),'fold_above_GLA_IC50':1000/base})
out={'base':{'aid':240937,'ic50_uM':base,'target':'human alpha-galactosidase A'},'selectivity_ic50':ratios,
     'stereoisomers':stereo,'panel_at_1000uM':at1000,'assays':{str(k):{'target':v['target_name'],'accession':v['target_accession'],'compound':v['compound']} for k,v in assays.items()}}
json.dump(out,open('/app/analysis/drug_assay_results.json','w'),indent=2)
print(json.dumps({'base':out['base'],'selectivity_ic50':ratios,'stereoisomers':stereo,'panel_at_1000uM':at1000},indent=2))
