import openpyxl,json,math
p='/app/analysis/raw/spd_Dataset_S1.xlsx';wb=openpyxl.load_workbook(p,read_only=True,data_only=True);ws=wb.active
headers=[c.value for c in next(ws.iter_rows(min_row=1,max_row=1))]
h={name:i for i,name in enumerate(headers)}
assays={}
for row in ws.iter_rows(min_row=2,values_only=True):
    if row[h['name']]=='chlorphenamine' and row[h['assay_group_name']] in ('HRH1 Binding','HRH1 agonist','HRH1 antagonist'):
        assays[row[h['assay_group_name']]]={'assay_id':row[h['assay_id']],'prefix':row[h['summarized prefix']],
          'summarized_AC50_uM':row[h['summarized IC50']],'N_curves_summarized':row[h['N CRC summarized']],'N_curves_total':row[h['N CRC total']],
          'combined_Cmax_uM':row[h['combined_Cmax_uM']],'combined_free_Cmax_uM':row[h['combined_free_Cmax_uM']]}
# Source/provenance for Cmax and PPB from SI Table S1
p2='/app/analysis/raw/spd_SI_tables_release.xlsx';wb2=openpyxl.load_workbook(p2,read_only=True,data_only=True);ws2=wb2['Table S1']
hdr=[c.value for c in next(ws2.iter_rows(min_row=3,max_row=3))];hh={n:i for i,n in enumerate(hdr)};single=None
for row in ws2.iter_rows(min_row=4,values_only=True):
    if row[hh['drugcentral name']]=='chlorphenamine':
        single={k:row[hh[k]] for k in ['Cmax source','Cmax tot (uM)','PPB source','PPB qualifier','PPB %','Cmax, free (uM)']};break
# Assay methods from Supplementary Table S2.
ws3=wb2['Table S2']; rows3=list(ws3.iter_rows(min_row=3,values_only=True)); h3=list(rows3[0]); ids={'15226','17008','49102','13013','49103'}
assay_details={}
for row in rows3[1:]:
    gid=str(row[h3.index('assay group ID')])
    if any(x.strip() in ids for x in gid.split(',')):
        assay_details[gid]={k:row[h3.index(k)] for k in ['assay name','Format','Mode','Readout','Technology','EntrezGeneID','EntrezGeneSymbol','Protein/Target/Name','Protein/Target/Species']}
assert single
cmax=single['Cmax tot (uM)']; free=single['Cmax, free (uM)']
func=assays['HRH1 antagonist']['summarized_AC50_uM']; bind=assays['HRH1 Binding']['summarized_AC50_uM']
out={
 'compound':{'name':'chlorphenamine','pubchem_cid':2725,'inchikey_pubchem':'SOYKEARSMXGVTM-UHFFFAOYSA-N','spd_struct_id':616},
 'assays_SPD':assays,
 'assay_details':assay_details,
 'exposure_secondary_compilation':single,
 'derived':{
   'free_over_total_fraction':free/cmax,
   'free_Cmax_over_functional_AC50':free/func,
   'free_Cmax_over_binding_AC50':free/bind,
   'functional_AC50_over_free_Cmax':func/free,
   'binding_AC50_over_free_Cmax':bind/free,
   'single_site_peak_fractional_occupancy_functional_AC50':free/(free+func),
   'single_site_peak_fractional_occupancy_binding_AC50':free/(free+bind),
   'free_Cmax_uM':free,'functional_AC50_uM':func,'binding_AC50_uM':bind,
   'agonist_AC50_lower_bound_uM':assays['HRH1 agonist']['summarized_AC50_uM']}}
json.dump(out,open('/app/analysis/processed/drug_target_hrh1.json','w'),indent=2)
print(json.dumps(out,indent=2))
