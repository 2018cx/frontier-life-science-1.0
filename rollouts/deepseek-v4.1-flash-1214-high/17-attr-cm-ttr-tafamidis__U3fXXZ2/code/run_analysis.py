#!/usr/bin/env python3
"""Reproduce the key quantitative checks in report.md from raw files under raw/."""
import json, gzip, os, re, collections, math
from pathlib import Path
import numpy as np
from scipy import stats
from Bio.PDB import PDBParser, MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model
from Bio.PDB.Chain import Chain
import openpyxl

RAW=Path('/app/analysis/raw')
OUT=Path('/app/analysis')
AA={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

def jdump(name,obj):
    (OUT/name).write_text(json.dumps(obj,indent=2,default=str))

def check_uniprot():
    x=json.loads((RAW/'uniprot.txt').read_text())
    seq=x['sequence']['value']
    var=[f for f in x['features'] if f['type']=='Natural variant']
    dis=[c for c in x['comments'] if c['commentType']=='DISEASE']
    out={'accession':x['primaryAccession'],'length':len(seq),'sequence':seq,
         'natural_variant_features':len(var),
         'natural_variants_amyloid':sum('AMYLD1' in f.get('description','') or 'amyloid' in f.get('description','').lower() for f in var),
         'diseases':[c['disease']['acronym'] for c in dis],
         'pdb_crossrefs':sum(r['database']=='PDB' for r in x['uniProtKBCrossReferences'])}
    jdump('result_uniprot.json',out); return out

def check_clinvar(gnomad):
    x=json.loads((RAW/'clinvar_summary.json').read_text())
    recs=[]
    for k,v in x.items():
        if k=='uids':continue
        title=v.get('title',''); g=v.get('germline_classification') or {}; desc=g.get('description','')
        if not title.startswith('NM_000371.4(TTR):'):continue
        m=re.search(r'\(p\.([^)]+)\)',title); pc=v.get('protein_change','') or (m.group(1) if m else '')
        traits=[t.get('trait_name','') for t in g.get('trait_set',[])]
        recs.append((title,pc,desc,traits,v))
    prot=[r for r in recs if r[1] and not r[1].endswith('=')]
    plp=[r for r in prot if r[2] in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic')]
    card=[r for r in recs if any(('cardio' in t.lower() or 'heart' in t.lower() or 'amyloid' in t.lower()) for t in r[3])]
    out={'canonical_records':len(recs),'classification_counts':dict(collections.Counter(r[2] for r in recs)),
         'protein_changing_records':len(prot),'protein_changing_PLP_records':len(plp),
         'protein_changing_PLP_unique_pchanges':len(set(r[1] for r in plp)),
         'cardiac_or_amyloid_records':len(card),
         'PLP_trait_names':[{'p':r[1],'class':r[2],'traits':r[3]} for r in plp if any(('cardio' in t.lower() or 'heart' in t.lower() or 'amyloid' in t.lower()) for t in r[3])]}
    jdump('result_clinvar.json',out); return out

def check_gnomad():
    x=json.loads((RAW/'gnomad_ttr_gene_genome_exome.json').read_text())['data']['region']['variants']
    wanted=['18-31592974-G-A','18-31592902-G-A','18-31598647-C-T','18-31598655-G-A']
    d={}
    for v in x:
        if v['variantId'] in wanted:
            d[v['variantId']]={'rsids':v['rsids'],'pos':v['pos'],'ref':v['ref'],'alt':v['alt'],'genome':v['genome'],'exome':v['exome']}
    # V142I populations from detailed query
    q=json.loads((RAW/'gnomad_v142i_pop.json').read_text()) if (RAW/'gnomad_v142i_pop.json').exists() else None
    out={'variants':d,'v142i_by_population':q}
    jdump('result_gnomad.json',out); return out

def check_gtex():
    with gzip.open(RAW/'GTEx_gene_median_tpm.gct.gz','rt') as f:
        f.readline();f.readline();h=f.readline().rstrip().split('\t')
        for l in f:
            if l.startswith('ENSG00000118271'):
                p=l.rstrip().split('\t'); vals={h[i]:float(p[i]) for i in range(2,len(p))};break
    out={'tissue_count':len(vals),'top10':sorted(vals.items(),key=lambda kv:kv[1],reverse=True)[:10],
         'heart_left_ventricle':vals.get('Heart - Left Ventricle'),'heart_atrial_appendage':vals.get('Heart - Atrial Appendage')}
    jdump('result_gtex.json',out);return out

def check_cryoem():
    p=MMCIFParser(QUIET=True);out={}
    for id in ['8E7D','8E7H','8G9R','8GBR','8TDN']:
        ent=json.loads((RAW/f'entry_{id}.json').read_text())
        s=p.get_structure(id,str(RAW/f'{id}.cif'));m=next(iter(s));cs=list(m.get_chains())
        rs=[r for r in cs[0] if r.id[0]==' ']
        # distance between same-numbered CA atoms for all chains
        cas={c.id:{r.id[1]:r['CA'].coord for r in c if r.id[0]==' ' and 'CA' in r} for c in cs}
        pairs=[]
        for a in range(len(cs)):
            for b in range(a+1,len(cs)):
                ca,cb=cs[a].id,cs[b].id;common=sorted(set(cas[ca])&set(cas[cb]))
                ds=[float(np.linalg.norm(cas[ca][i]-cas[cb][i])) for i in common]
                pairs.append({'pair':ca+'-'+cb,'median_CA_A':float(np.median(ds)),'min_CA_A':float(min(ds)),'frac_lt_6A':float(np.mean(np.array(ds)<6))})
        # all-atom interface sizes of chain A with B,C,D,E using SASA on clean protein chain copies
        # count key residues
        res={pos:cs[0][pos].resname for pos in [11,30,65,68,70,79,84,88,109,117,122] if pos in cs[0]}
        out[id]={'title':ent['struct']['title'],'resolution':ent['rcsb_entry_info'].get('resolution_combined'),
                 'pdbx_keywords':ent.get('struct_keywords',{}).get('pdbx_keywords'),
                 'n_model_chains':len(cs),'chain0_residues':len(rs),'chain0_range':[min(r.id[1] for r in rs),max(r.id[1] for r in rs)],
                 'chain0_selected_residues':res,'pairwise_CA':pairs}
    jdump('result_cryoem.json',out);return out

def sasa_buried(id, path, c1, c2, parser='cif'):
    # fresh parse; chain copies copied to independent model
    p=MMCIFParser(QUIET=True) if parser=='cif' else PDBParser(QUIET=True)
    def load(): return next(iter(p.get_structure('x',str(path))))
    def cp(ch):
        nc=Chain(ch.id)
        for r in ch:
            if r.id[0]==' ': nc.add(r.copy())
        return nc
    def one(ch):
        m=load(); st=Structure('s'); mm=Model(0); st.add(mm); nc=cp(m[ch]);mm.add(nc)
        ShrakeRupley().compute(st,level='S');return sum(a.sasa for a in nc.get_atoms())
    s1,s2=one(c1),one(c2)
    m=load(); st=Structure('d'); mm=Model(0); st.add(mm); a=cp(m[c1]); b=cp(m[c2]); mm.add(a);mm.add(b)
    ShrakeRupley().compute(st,level='S'); d=sum(a.sasa for a in mm.get_atoms())
    return float(s1+s2-d)

def check_tafamidis_structs():
    p=PDBParser(QUIET=True);out={}
    for id in ['3TCT','4HIS','6E6Z','6E72','6E74','6E77','6FFT','8YQD','9S94','9S95']:
        s=p.get_structure(id,str(RAW/f'{id}.pdb'));m=s[0];cs=list(m.get_chains());ligs=[];prots=[]
        for c in cs:
            for r in c:
                if r.id[0]==' ':
                    prots.append((c.id,r))
                elif r.resname=='3MI':
                    ligs.append((c.id,r))
        contacts=[]
        for c,r in ligs:
            aa=[a for a in r if a.altloc in (' ','A')]
            cc=[]
            for pc,pr in prots:
                pa=[a for a in pr.get_atoms() if a.altloc in (' ','A') and a.element!='H']
                if not pa: continue
                d=min(float(np.linalg.norm(a.coord-b.coord)) for a in aa if a.element!='H' for b in pa)
                if d<=4.0: cc.append((pr.resname,int(pr.id[1]),round(d,2)))
            contacts.append({'chain':c,'resseq':int(r.id[1]),'n_contacts_4A':len(cc),'contacts':sorted(cc,key=lambda x:x[2])})
        # dimer interface A-B
        try: bur=sasa_buried(id,RAW/f'{id}.pdb','A','B','pdb')
        except Exception as e: bur=None
        out[id]={'n_chains':len(cs),'n_protein_residues':len(prots),'n_tafamidis_3MI':len(ligs),
                 'dimer_interface_buried_A2':bur,'ligand_contacts':contacts}
    # non-tafamidis comparator tolcapone
    for id,lig in [('4D7B','TCW')]:
        s=p.get_structure(id,str(RAW/f'{id}.pdb'));m=s[0];cs=list(m.get_chains());prots=[];ligs=[]
        for c in cs:
            for r in c:
                if r.id[0]==' ':prots.append((c.id,r))
                elif r.resname==lig:ligs.append((c.id,r))
        out[id]={'n_chains':len(cs),'ligand':lig,'n_ligands':len(ligs),'dimer_interface_buried_A2':sasa_buried(id,RAW/f'{id}.pdb','A','B','pdb')}
    jdump('result_tafamidis_structs.json',out);return out

def check_pubchem():
    x=json.loads((RAW/'pubchem_assay_summary_cid.json').read_text());cols=x['Table']['Columns']['Column'];rows=[dict(zip(cols,r['Cell'])) for r in x['Table']['Row']]
    tr=[r for r in rows if r['Target GeneID']=='7276']
    active=[r for r in tr if r['Activity Outcome']=='Active']
    out={'compound_name':'tafamidis','CID':11001318,'total_assay_rows':len(rows),'TTR_assay_rows':len(tr),
         'TTR_active_rows':len(active),'TTR_active_confirmatory':sum(r['Assay Type']=='Confirmatory' for r in active),
         'TTR_active_other':sum(r['Assay Type']=='Other' for r in active),
         'TTRAssayOutcomes':dict(collections.Counter(r['Activity Outcome'] for r in tr)),
         'TTR_confirmatory_active':[{'AID':r['AID'],'value_uM':r['Activity Value [uM]'],'metric':r['Activity Name'],'assay':r['Assay Name'],'PMID':r['PubMed ID']} for r in active if r['Assay Type']=='Confirmatory']}
    jdump('result_pubchem.json',out);return out

def check_geo67784():
    lines=gzip.open(RAW/'GSE67784_series_matrix.txt.gz','rt',errors='replace').read().splitlines()
    for l in lines:
        if l.startswith('!Sample_geo_accession'): gsms=[x.strip('"') for x in l.split('\t')[1:]]
        if l.startswith('!Sample_source_name_ch1'): sources=[x.strip('"') for x in l.split('\t')[1:]]
        if l.startswith('!Sample_characteristics_ch1') and 'age:' in l: ages=[x.split('age:')[-1].strip('" ') for x in l.split('\t')[1:]]
    idx=next(i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_begin'))
    rows={}
    for l in lines[idx+2:]:
        if l.startswith('!series_matrix_table_end'):break
        p=l.split('\t'); rows[p[0].strip('"')]=np.array([float(x) for x in p[1:]])
    vals=rows['8020795']; out={'n_samples':len(gsms),'n_probes':len(rows),'TTR_probe':'8020795','groups':{}}
    for g in sorted(set(sources)):
        ix=[i for i,s in enumerate(sources) if s==g];v=vals[ix]
        out['groups'][g]={'n':len(ix),'mean':round(float(v.mean()),4),'sd':round(float(v.std(ddof=1)),4),'median':round(float(np.median(v)),4)}
    comps=[]
    for a,b in [('Symptomatic Male','Male Control'),('Symptomatic Female','Female Control'),('Asymptomatic Male','Male Control'),('Asymptomatic Female','Female Control'),('Tafamidis Treated Male','Symptomatic Male'),('Tafamidis Treated Female','Symptomatic Female')]:
        x=vals[[i for i,s in enumerate(sources) if s==a]];y=vals[[i for i,s in enumerate(sources) if s==b]]
        comps.append({'a':a,'b':b,'diff_mean':round(float(x.mean()-y.mean()),4),'MW_p':float(stats.mannwhitneyu(x,y).pvalue),'Welch_p':float(stats.ttest_ind(x,y,equal_var=False).pvalue)})
    out['comparisons']=comps
    out['age_valid_n']=sum(a not in ('_','') for a in ages)
    out['age_spearman']=list(map(float,stats.spearmanr([float(a) for a in ages if a not in ('_','')],vals[[i for i,a in enumerate(ages) if a not in ('_','')]])))
    jdump('result_geo67784.json',out);return out

def check_geo153541():
    with gzip.open(RAW/'GSE153541_cell_metadata.txt.gz','rt') as f:
        hdr=f.readline().strip().split('\t');meta={}
        for l in f:p=l.strip().split('\t');meta[p[0]]=dict(zip(hdr,p))
    with gzip.open(RAW/'GSE153541_raw_star_counts_trimmed.txt.gz','rt') as f:
        cells=f.readline().strip().split('\t')[1:];rows={}
        for l in f:
            p=l.rstrip().split('\t');rows[p[0]]=np.array(list(map(float,p[1:])))
    specials={'N_unmapped','N_multimapping','N_noFeature','N_ambiguous','__no_feature','__ambiguous','__too_low_aQual','__not_aligned','__alignment_not_unique','EGFP_EXTRA','MCHERRY','TDTOMATO_EXTRA_IVS'}
    tot=np.zeros(len(cells))
    for k,v in rows.items():
        if k not in specials and not k.startswith('ERCC'):tot+=v
    vals=rows['ENSG00000118271'];cond=np.array([meta[c]['condition'] for c in cells]);cpm=np.divide(vals,tot,out=np.zeros_like(vals),where=tot>0)*1e6;logp=np.log2(cpm+1)
    out={'n_cells_total':len(cells),'n_cells_matched_metadata':len(cells),'metadata_counts':dict(collections.Counter(meta[c]['condition'] for c in cells)),
         'cells_total_counts_zero':int(np.sum(tot==0)),'cells_total_counts_lt1000':int(np.sum(tot<1000)),
         'TTR_row':'ENSG00000118271','all':{},'qc_tot_ge_1000':{}}
    for label,mask in [('all',np.ones(len(cells),bool)),('qc_tot_ge_1000',tot>=1000)]:
        for c in ['COR','UNCOR']:
            ix=mask&(cond==c);out[label][c]={'n':int(ix.sum()),'median_CPM':float(np.median(cpm[ix])) if ix.sum() else None,'mean_CPM':float(cpm[ix].mean()) if ix.sum() else None,'pct_nonzero':float(100*np.mean(vals[ix]>0)) if ix.sum() else None,'median_total':float(np.median(tot[ix])) if ix.sum() else None}
        out[label]['MW_log2CPM_p']=float(stats.mannwhitneyu(logp[mask&(cond=='COR')],logp[mask&(cond=='UNCOR')]).pvalue)
    jdump('result_geo153541.json',out);return out

def check_geo175917():
    with gzip.open(RAW/'GSE175917_raw_counts.txt.gz','rt') as f:
        h=f.readline().strip().split('\t');cols=h[1:];rows={}
        for l in f:p=l.rstrip().split('\t');rows[p[0]]=np.array(list(map(float,p[1:])))
    tot=np.sum(list(rows.values()),axis=0)
    out={'columns':cols,'n_genes':len(rows),'total_counts':tot.tolist(),
         'rat_TTR_direct_count_rows':[k for k in rows if k.endswith('000000072424') or k=='ENSRNOG00000007243'],
         'note':'raw count matrix has Ensembl rat IDs only; no gene name/annotation file was bundled in the SUPP file downloaded.'}
    jdump('result_geo175917.json',out);return out

def check_kinetics():
    out={}
    for fn,label in [(RAW/'Fluorescence_intensity_kinetics_Raw_data.xlsx','ThT_fluorescence'),(RAW/'Optical_density_kinetics_Raw_data.xlsx','OD')]:
        wb=openpyxl.load_workbook(fn,data_only=True);ws=wb.active;rows={}
        for r in range(2,ws.max_row+1):
            name=ws.cell(r,1).value;v=np.array([ws.cell(r,c).value for c in range(2,ws.max_column+1)],float);rows[name]=v
        res={}
        for cond in ['37C 0RPM','37C 20RPM','60C 20RPM','60C 0RPM','RT 20RPM']:
            creg={}
            for var in ['WT','A97S','V30M']:
                c=rows[f'{cond} {var} 0M'];t=rows[f'{cond} {var} 2.0M'];dc=c[15:18]-c[:3].mean();dt=t[15:18]-t[:3].mean()
                creg[var]={'delta0_mean':float(dc.mean()),'delta2M_mean':float(dt.mean()),'contrast':float(dc.mean()-dt.mean()),'Welch_p':float(stats.ttest_ind(dc,dt,equal_var=False).pvalue)}
            res[cond]=creg
        out[label]=res
    jdump('result_kinetics.json',out);return out

def check_hdx():
    def load(fn):
        wb=openpyxl.load_workbook(fn,data_only=True);ws=wb.active; data={}
        for r in range(3,ws.max_row+1):
            st=ws.cell(r,1).value;key=(ws.cell(r,2).value,ws.cell(r,3).value,ws.cell(r,4).value,ws.cell(r,6).value)
            vals={t:[ws.cell(r,c).value for c in cols] for t,cols in [('30s',[11,17]),('150s',[23,29]),('900s',[35,41]),('5400s',[47,53]),('14400s',[59,65])]}
            data.setdefault(st,{})[key]={t:np.mean([z for z in v if isinstance(z,(int,float))]) for t,v in vals.items() if any(isinstance(z,(int,float)) for z in v)}
        return data
    out={}
    for fn,comps in [(RAW/'wt-ppr_final_TTR.xlsx',[('TTR_WT','TTR_M23'),('TTR_WT','TTR_WT_Tol')]),(RAW/'v30m-ppr_TTR.xlsx',[('TTR_V30M','V30M+M23'),('TTR_V30M','V30M+Tolcopone')])]:
        d=load(fn)
        for a,b in comps:
            A,B=d[a],d[b]; ob={'unique_peptides_parent':len(A),'unique_peptides_ligand':len(B),'common':len(set(A)&set(B))}
            for t in ['150s','14400s']:
                diffs=[A[k][t]-B[k][t] for k in set(A)&set(B) if t in A[k] and t in B[k]]
                ob[t]={'n':len(diffs),'mean_parent_minus_ligand':float(np.mean(diffs)),'median':float(np.median(diffs)),'paired_t_p':float(stats.ttest_1samp(diffs,0).pvalue),'wilcoxon_p':float(stats.wilcoxon(diffs).pvalue)}
            out[a+'_vs_'+b]=ob
    jdump('result_hdx.json',out);return out


def check_variant_fibrils():
    p=MMCIFParser(QUIET=True);out={}
    for id in ['9PX9','9BYN','9BZS']:
        ent=json.loads((RAW/f'entry_{id}.json').read_text())
        s=p.get_structure(id,str(RAW/f'{id}.cif'));m=next(iter(s));cs=list(m.get_chains());rs=[r for r in cs[0] if r.id[0]==' ']
        vars={pos:cs[0][pos].resname for pos in [30,50,70,84,122,142] if pos in cs[0]}
        out[id]={'title':ent['struct']['title'],'resolution':ent['rcsb_entry_info'].get('resolution_combined'),'n_model_chains':len(cs),'chain0_residues':len(rs),'chain0_range':[min(r.id[1] for r in rs),max(r.id[1] for r in rs)],'variant_positions':vars}
    jdump('result_variant_fibrils.json',out);return out


if __name__=='__main__':
    results={}
    results['uniprot']=check_uniprot()
    # detailed population JSON needs separate file; create if missing not invoked
    results['clinvar']=check_clinvar(None)
    results['gnomad']=check_gnomad()
    results['gtex']=check_gtex()
    results['cryoem']=check_cryoem()
    results['tafamidis_structs']=check_tafamidis_structs()
    results['pubchem']=check_pubchem()
    results['geo67784']=check_geo67784()
    results['geo153541']=check_geo153541()
    results['geo175917']=check_geo175917()
    results['kinetics']=check_kinetics()
    results['hdx']=check_hdx()
    results['variant_fibrils']=check_variant_fibrils()
    jdump('results_summary.json',results)
    print('Wrote',OUT/'results_summary.json')
    for k,v in results.items():print(k,'done')
