#!/usr/bin/env python3
"""Reproducible target-level analysis of GEO counts, severity cohorts, and PDB complex."""
from pathlib import Path
import gzip, csv, json, re, tarfile, io, xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, ttest_ind
from scipy.spatial.distance import cdist
import statsmodels.formula.api as smf
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio import SeqIO
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

ROOT=Path('/app/analysis')
DATA=ROOT/'data'
OUT=ROOT/'results.txt'
lines=[]
def emit(s=''):
    print(s); lines.append(str(s))

def parse_geo_meta(path):
    records={}
    with gzip.open(path,'rt',errors='replace') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'): break
            if not line.startswith('!Sample_'): continue
            fields=next(csv.reader([line.rstrip('\n')], delimiter='\t'))
            key=fields[0][8:]
            vals=fields[1:]
            records.setdefault(key,[]).append(vals)
    geo=records['geo_accession'][0]
    titles=records.get('title',[['']*len(geo)])[0]
    rows=[{'gsm':g,'title':t} for g,t in zip(geo,titles)]
    for key,arr in records.items():
        if key.startswith('characteristics_ch1'):
            for vals in arr:
                for row,val in zip(rows, vals):
                    if ': ' in val:
                        k,v=val.split(': ',1); row[k.lower()]=v
    return pd.DataFrame(rows)

def series_matrix(path):
    with gzip.open(path,'rt',errors='replace') as f:
        found=False; rows=[]
        for line in f:
            if line.startswith('!series_matrix_table_begin'):
                found=True; continue
            if line.startswith('!series_matrix_table_end'): break
            if found and line.strip(): rows.append(line)
    return pd.read_csv(pd.io.common.StringIO(''.join(rows)),sep='\t',quotechar='"',index_col=0)

def platform_annotation(gpl):
    if gpl=='GPL6480':
        return pd.read_csv(DATA/'GPL6480.annot.gz',sep='\t',skiprows=28,low_memory=False), 'Gene symbol'
    if gpl=='GPL14550':
        with gzip.open(DATA/'GPL14550.platform.soft.gz','rt',errors='replace') as f:
            tab=[]; active=False
            for line in f:
                if line.startswith('ID\tSPOT_ID\tCONTROL_TYPE\t'):
                    active=True
                if active and line.startswith('!platform_table_end'): break
                if active: tab.append(line)
        return pd.read_csv(pd.io.common.StringIO(''.join(tab)),sep='\t',low_memory=False), 'GENE_SYMBOL'
    raise ValueError(gpl)

def median_ratio_sizefactor(counts):
    a=np.asarray(counts,dtype=float)
    # geometric mean across samples; exclude genes with any zero as standard DESeq-style median ratio.
    good=(a>0).all(axis=1)
    if good.sum()<100: raise ValueError('too few genes for median ratio')
    gm=np.exp(np.log(a[good]).mean(axis=1))
    sf=np.median(a[good]/gm[:,None],axis=0)
    return sf/np.exp(np.log(sf).mean())

def norm_logcounts(counts):
    sf=median_ratio_sizefactor(counts)
    # Composition correction: use ratio size factor in place of raw libsize, as counts are raw counts.
    return np.log2(np.asarray(counts)/sf[None,:]+0.5), sf

def fit_target_counts(path, kind):
    if kind=='lung':
        df=pd.read_csv(path)
        genes=df.pop('symbol').astype(str)
        counts=df.set_index(pd.Index(genes)).apply(pd.to_numeric,errors='coerce').fillna(0)
        meta=parse_geo_meta(DATA/'GSE150910_series_matrix.txt.gz').set_index('title',drop=False).loc[counts.columns].reset_index(drop=True)
        assert (meta.title.to_numpy()==counts.columns).all()
        target=counts.loc['TNIK'].to_numpy(dtype=float)
        mat,sf=norm_logcounts(counts.to_numpy())
        expr=mat[list(counts.index).index('TNIK')]
        meta['expr']=expr
        meta['age_num']=pd.to_numeric(meta['age'],errors='coerce')
        meta['ipf']=(meta.diagnosis=='ipf').astype(int)
        emit('\n[GSE150910 whole lung RNA-seq]')
        emit(f'samples={len(meta)} diagnosis_counts={meta.diagnosis.value_counts().to_dict()} TNIK_count_nonzero={(target>0).sum()}/{len(target)}')
        emit(f'median-ratio size factors: min={sf.min():.3f} max={sf.max():.3f}')
        emit('group by institution: '+repr(pd.crosstab(meta.institution,meta.diagnosis).to_dict()))
        emit('group by specimen type: '+repr(pd.crosstab(meta['sample type'],meta.diagnosis).to_dict()))
        meta['smoking']=meta.ever_smoked.where(meta.ever_smoked.isin(['yes','no']),'unknown')
        ipf_control=meta[meta.diagnosis.isin(['ipf','control'])].copy()
        for name,formula in [
          ('unadjusted','expr ~ ipf'),
          ('adjusted age+sex+smoking+institution+sample type+batch','expr ~ ipf + age_num + C(sex) + C(smoking) + C(institution) + C(Q("sample type")) + C(batch)')]:
            sub=ipf_control if name=='unadjusted' else ipf_control.dropna(subset=['expr','ipf','age_num','sex','institution','sample type','batch'])
            model=smf.ols(formula,data=sub).fit(cov_type='HC3')
            b=model.params['ipf']; lo,hi=model.conf_int().loc['ipf']
            x=model.model.exog
            emit(f'{name}: n={int(model.nobs)} beta_log2={b:.3f} ratio={2**b:.3f} 95%CI=[{lo:.3f},{hi:.3f}] p={model.pvalues["ipf"]:.4g}; rank={np.linalg.matrix_rank(x)}/{x.shape[1]}')
            # The contrast is separately identifiable even if some nuisance factors are redundant.
            if name!='unadjusted':
                j=model.model.exog_names.index('ipf')
                emit(f'diagnosis adds rank={np.linalg.matrix_rank(x)-np.linalg.matrix_rank(np.delete(x,j,axis=1))}')
        for g in ('ipf','chp'):
            a=meta.loc[meta.diagnosis==g,'expr']; b=meta.loc[meta.diagnosis=='control','expr']
            emit(f'{g} vs control (descriptive, Welch): n={len(a)}/{len(b)} delta_log2={a.mean()-b.mean():.3f} p={ttest_ind(a,b,equal_var=False).pvalue:.4g}')
        return
    if kind=='fibroblast':
        raw=pd.read_csv(path,sep='\t')
        symbols=raw['Gene_Symbol'].astype(str)
        countcols=[c for c in raw.columns if c.startswith(('IPF','NC'))]
        meta=parse_geo_meta(DATA/'GSE301181_series_matrix.txt.gz').set_index('title',drop=False).loc[countcols].reset_index(drop=True)
        meta['ipf']=meta.title.str.startswith('IPF').astype(int)
        tab=raw.loc[symbols=='TNIK',countcols]
        if len(tab)!=1: raise ValueError(f'TNIK rows in fibroblast data: {len(tab)}')
        counts=tab.iloc[0].to_numpy(dtype=float)
        mat,sf=norm_logcounts(raw[countcols].to_numpy(dtype=float))
        idx=np.flatnonzero(symbols.to_numpy()=='TNIK')[0]
        # lookup symbols for activation markers
        sym_to_idx={s:i for i,s in enumerate(symbols) if s not in ('nan','')}
        meta['tnik']=mat[idx]
        emit('\n[GSE301181 primary lung fibroblast RNA-seq]')
        emit(f'samples={len(meta)} IPF={int(meta.ipf.sum())} control={int((1-meta.ipf).sum())} TNIK_count_nonzero={(counts>0).sum()}/{len(counts)}')
        model=smf.ols('tnik ~ ipf',data=meta).fit(cov_type='HC3')
        b=model.params['ipf']; lo,hi=model.conf_int().loc['ipf']
        emit(f'IPF vs control: beta_log2={b:.3f} ratio={2**b:.3f} 95%CI=[{lo:.3f},{hi:.3f}] p={model.pvalues["ipf"]:.4g}')
        # Spearman between TNIK and selected activation genes among IPF fibroblast samples only.
        names=['ACTA2','COL1A1','COL3A1','TAGLN','CCN2' if 'CCN2' in sym_to_idx else 'CTGF']
        marker_idx=[sym_to_idx[g] for g in names if g in sym_to_idx]
        marker_matrix=mat[marker_idx]
        score=((marker_matrix-marker_matrix.mean(axis=1,keepdims=True))/marker_matrix.std(axis=1,ddof=1,keepdims=True)).mean(axis=0)
        meta['activation_score']=score
        rawcorr=[]
        for gene in names:
            if gene not in sym_to_idx: continue
            vals=mat[sym_to_idx[gene],meta.ipf.to_numpy().astype(bool)]
            r,p=spearmanr(meta.loc[meta.ipf.astype(bool),'tnik'],vals)
            rawcorr.append((gene,r,p))
        # Holm adjustment across marker correlation family
        from statsmodels.stats.multitest import multipletests
        adj=multipletests([x[2] for x in rawcorr],method='holm')[1] if rawcorr else []
        for (gene,r,p),q in zip(rawcorr,adj): emit(f'within-IPF Spearman TNIK~{gene}: rho={r:.3f} p={p:.4g} Holm_p={q:.4g}')
        r,p=spearmanr(meta.loc[meta.ipf.eq(1),'tnik'],meta.loc[meta.ipf.eq(1),'activation_score'])
        emit(f'within-IPF activation score (mean standardized expression of available markers): rho={r:.3f} p={p:.4g}')
        # A repeated numeric suffix may be a shared donor; average those samples as a sensitivity check.
        meta['suffix']=meta.title.str.split('_').str[-1]
        shared=meta.suffix[meta.suffix.duplicated(keep=False)].unique()
        clustered=meta.groupby(['ipf','suffix'],as_index=False)[['tnik','activation_score']].mean()
        m=smf.ols('tnik ~ ipf',data=clustered).fit(cov_type='HC3')
        emit(f'collapsed common title suffixes={len(shared)}; n={len(clustered)}; IPF beta={m.params["ipf"]:.3f} p={m.pvalues["ipf"]:.4g}')
        return

def tgfb():
    geo='GSE272972'
    meta=parse_geo_meta(DATA/f'{geo}_series_matrix.txt.gz').set_index('gsm')
    cols={}
    with tarfile.open(DATA/f'{geo}_RAW.tar') as tf:
        for member in tf.getmembers():
            if not member.isfile() or not member.name.endswith('.tabular.gz'): continue
            gsm=re.match(r'(GSM\d+)',Path(member.name).name)[1]
            x=pd.read_csv(io.BytesIO(tf.extractfile(member).read()),compression='gzip',sep='\t',index_col=0)
            cols[gsm]=x.iloc[:,0]
    c=pd.DataFrame(cols)
    m=meta.loc[c.columns]
    use=m.title.str.startswith('CRISPR control')
    c=c.loc[:,use]
    m=m.loc[use]; t=m.treatment!='control'
    emit(f'\n[{geo} primary lung fibroblasts, nontargeting CRISPR only] vehicle={int((~t).sum())} TGFb1={int(t.sum())}')
    logc=norm_logcounts(c)[0]
    for gene,gid in [('TNIK',23043),('ACTA2',59),('COL1A1',1277),('CTHRC1',115908)]:
        y=logc[c.index.get_loc(gid)]; a=y[t.to_numpy()]; b=y[~t.to_numpy()]
        test=ttest_ind(a,b,equal_var=False)
        lo,hi=test.confidence_interval()
        emit(f'{gene} Entrez {gid}: controls={np.round(b,3).tolist()} treated={np.round(a,3).tolist()} delta_log2={a.mean()-b.mean():.3f} Welch95%CI=[{lo:.3f},{hi:.3f}] Welch_p={test.pvalue:.4g}')
    geo='GSE293962'
    c=pd.read_csv(DATA/f'{geo}_genes.count.matrix.csv.gz',index_col=0)
    m=parse_geo_meta(DATA/f'{geo}_series_matrix.txt.gz').set_index('title').loc[c.columns]
    use=m.treatment.isin(['Control','Ad-TGFβ1'])
    c=c.loc[:,use]; m=m.loc[use]; t=m.treatment!='Control'
    emit(f'\n[{geo} lung fibroblasts] Control={int((~t).sum())} Ad-TGFb1={int(t.sum())}')
    logc=norm_logcounts(c)[0]
    for gene in ['TNIK','ACTA2','COL1A1','CTHRC1']:
        if gene not in c.index: continue
        y=logc[c.index.get_loc(gene)]; a=y[t.to_numpy()]; b=y[~t.to_numpy()]
        test=ttest_ind(a,b,equal_var=False)
        lo,hi=test.confidence_interval()
        emit(f'{gene}: controls={np.round(b,3).tolist()} treated={np.round(a,3).tolist()} delta_log2={a.mean()-b.mean():.3f} Welch95%CI=[{lo:.3f},{hi:.3f}] Welch_p={test.pvalue:.4g}')

def lung_replication():
    path=DATA/'GSE110147_series_matrix.txt.gz'
    mat=series_matrix(path)
    m=parse_geo_meta(path).set_index('gsm').loc[mat.columns]
    with gzip.open(DATA/'GPL6244.annot.gz','rt',errors='replace') as f:
        rows=(line for line in f if not line.startswith(('!','^','#')))
        reader=csv.DictReader(rows,delimiter='\t')
        ids=[r['ID'] for r in reader if r.get('Gene symbol')=='TNIK' and r.get('Gene ID')=='23043']
    expr=mat.loc[mat.index.astype(str).isin(ids)]
    assert len(expr)==1
    labels=m['disease state'].str.lower()
    emit(f'\n[GSE110147 whole lung microarray] TNIK transcript cluster={expr.index.tolist()} groups={labels.value_counts().to_dict()}')
    y=expr.iloc[0]
    control=y[labels=='normal control']
    for label in ('idiopathic pulmonary fibrosis','non-specific interstitial pneumonia'):
        sample=y[labels==label]
        if sample.empty or control.empty: continue
        test=ttest_ind(sample,control,equal_var=False)
        lo,hi=test.confidence_interval()
        emit(f'{label} vs normal control: n={len(sample)}/{len(control)} delta_expression={sample.mean()-control.mean():.3f} Welch95%CI=[{lo:.3f},{hi:.3f}] Welch_p={test.pvalue:.4g}')

# Severity metadata + expression for LGRC GSE47460, separated platform matrices.
def severity(gpl):
    path=DATA/f'GSE47460_{gpl}_series_matrix.txt.gz'
    mat=series_matrix(path)
    meta=parse_geo_meta(path).set_index('gsm',drop=False).loc[mat.columns].reset_index(drop=True)
    ann,symbol_col=platform_annotation(gpl)
    hits=ann.loc[ann[symbol_col].astype(str).str.split('///').apply(lambda x:'TNIK' in x),['ID',symbol_col]]
    if len(hits)==0: raise ValueError('no TNIK probes found')
    emit(f'\n[GSE47460 {gpl}] annotated TNIK probes={hits.ID.tolist()}')
    # average probes when multiple, retaining log-scale expression
    annotated_probeids=hits.ID.tolist()
    expr=mat.loc[mat.index.astype(str).isin(annotated_probeids)].apply(pd.to_numeric,errors='coerce')
    if expr.empty: raise ValueError('TNIK probe missing in expression matrix')
    probeids=expr.index.astype(str).tolist()
    emit(f'probes present in matrix={probeids}')
    vals=expr.mean(axis=0).to_numpy()
    meta['tnik']=vals
    # select precisely annotated UIP/IPF; lower FVC/DLCO is worse physiological severity
    ipf=meta.get('ild subtype',pd.Series('',index=meta.index)).astype(str).str.contains(r'2-UIP/IPF',regex=True)
    ipf=ipf & meta.get('disease state',pd.Series('',index=meta.index)).astype(str).str.lower().str.contains('interstitial')
    meta=meta.loc[ipf].copy()
    meta['fvc']=pd.to_numeric(meta.get('%predicted fvc (pre-bd)',pd.Series(index=meta.index,dtype=float)),errors='coerce')
    meta['dlco']=pd.to_numeric(meta.get('%predicted dlco',pd.Series(index=meta.index,dtype=float)),errors='coerce')
    meta['age_num']=pd.to_numeric(meta['age'],errors='coerce')
    emit(f'IPF/UIP samples={len(meta)}; FVC observed={meta.fvc.notna().sum()} DLCO observed={meta.dlco.notna().sum()}')
    for outcome in ('fvc','dlco'):
        sub=meta.dropna(subset=[outcome,'tnik','age_num','sex'])
        if len(sub)<8: emit(f'{outcome}: insufficient complete observations n={len(sub)}'); continue
        rho,p=spearmanr(sub.tnik,sub[outcome])
        sub=sub.copy(); sub[outcome+'_10']=sub[outcome]/10
        model=smf.ols(f'tnik ~ {outcome}_10 + age_num + C(sex)',data=sub).fit(cov_type='HC3')
        b=model.params[outcome+'_10']; lo,hi=model.conf_int().loc[outcome+'_10']
        emit(f'{outcome}: n={len(sub)} Spearman_rho={rho:.3f} p={p:.4g}; adjusted beta_per_10pct={b:.4f} 95%CI=[{lo:.4f},{hi:.4f}] p={model.pvalues[outcome+"_10"]:.4g}')
        sub=sub.dropna(subset=['smoker?']).copy()
        if len(sub)>=8:
            sub['smoking']=sub['smoker?']
            m=smf.ols(f'tnik ~ {outcome}_10 + age_num + C(sex) + C(smoking)',data=sub).fit(cov_type='HC3')
            lo,hi=m.conf_int().loc[outcome+'_10']
            emit(f'{outcome} adding smoking: n={len(sub)} beta_per_10pct={m.params[outcome+"_10"]:.4f} 95%CI=[{lo:.4f},{hi:.4f}] p={m.pvalues[outcome+"_10"]:.4g}')
    donor_key=meta.title.str.extract(r'^(LT\d+)')[0]
    emit(f'distinct title-derived subject keys={donor_key.nunique()} of {len(meta)}; unparsed={donor_key.isna().sum()}')
    return set(donor_key.dropna())

# Direct structure analysis.
def structure():
    path=DATA/'8ZML.cif'
    parser=MMCIFParser(QUIET=True)
    structure=parser.get_structure('8ZML',str(path))
    model=structure[0]
    ligand_res=[r for c in model for r in c if r.resname=='A1D8H']
    if not ligand_res: raise ValueError('A1D8H ligand missing')
    ligatoms=[a for r in ligand_res for a in r if a.element not in ('H','D')]
    protatoms=[a for c in model for r in c if r.id[0]==' ' for a in r if a.element not in ('H','D')]
    # Use brute force distances between ligand atoms and protein atoms; small crystal complex.
    coords=np.array([a.coord for a in ligatoms]); pcoords=np.array([a.coord for a in protatoms])
    d=np.sqrt(((coords[:,None,:]-pcoords[None,:,:])**2).sum(axis=2))
    min_d=d.min()
    close4=np.where(d<4.0)
    contact_atoms={(protatoms[j].get_parent().get_parent().id,protatoms[j].get_parent().id[1],protatoms[j].get_parent().resname) for j in close4[1]}
    bychain={}
    for ch,n,res in contact_atoms: bychain.setdefault(ch,set()).add((n,res))
    emit('\n[RCSB 8ZML X-ray complex]')
    ent=json.loads((DATA/'8ZML_entry.json').read_text())
    poly=json.loads((DATA/'8ZML_polymer_entity_1.json').read_text())
    res=ent.get('rcsb_entry_info',{}).get('resolution_combined',[None])[0]
    gene=poly.get('entity_src_gen',[{}])[0].get('pdbx_gene_src_gene')
    taxid=poly.get('entity_src_gen',[{}])[0].get('pdbx_gene_src_ncbi_taxonomy_id')
    seq=poly.get('entity_poly',{}).get('pdbx_seq_one_letter_code_can','')
    emit(f'resolution_A={res}; protein_entity={gene} human taxid={taxid}, deposited construct length={len(seq)} aa; ligand_name=Rentosertib; ligand_component=A1D8H')
    uniprot=str(SeqIO.read(DATA/'Q9UKE5.fasta','fasta').seq)
    emit(f'8ZML construct sequence exact match to UniProt Q9UKE5={seq in uniprot}; first canonical position={uniprot.find(seq)+1}')
    emit(f'ligand heavy atoms={len(ligatoms)}; min ligand-protein heavy-atom distance={min_d:.2f} A; unique contacting residues <4.0 A={len(contact_atoms)}')
    for ch,residues in sorted(bychain.items()):
        emit(f'chain {ch} contacts (<4 A): '+', '.join(f'{aa}{n}' for n,aa in sorted(residues)))
    # Independent PubChem SDF graph comparison with CCD component SMILES from CIF through dictionary endpoint downloaded.
    mol=Chem.SDMolSupplier(str(DATA/'TNIK_rentosertib_pubchem.sdf'),removeHs=True)[0]
    ccd=Chem.SDMolSupplier(str(DATA/'A1D8H_ideal.sdf'),removeHs=True)[0]
    prop=json.loads((DATA/'TNIK_rentosertib_pubchem_properties.json').read_text())['PropertyTable']['Properties'][0]
    emit(f'PubChem CID=164938183; InChIKey={prop.get("InChIKey")}; canonical_smiles={prop.get("ConnectivitySMILES",prop.get("CanonicalSMILES"))}')
    te=rdMolStandardize.TautomerEnumerator()
    pubchem_taut=Chem.MolToSmiles(te.Canonicalize(mol),isomericSmiles=True)
    ccd_taut=Chem.MolToSmiles(te.Canonicalize(ccd),isomericSmiles=True)
    emit(f'PubChem vs PDB ligand heavy atoms={mol.GetNumHeavyAtoms()}/{ccd.GetNumHeavyAtoms()}; tautomer-normalized structures identical={pubchem_taut==ccd_taut}; formula={rdMolDescriptors.CalcMolFormula(mol)}')
    cif=MMCIF2Dict(str(path))
    emit(f'8ZML Rwork={cif["_refine.ls_R_factor_R_work"][0]} Rfree={cif["_refine.ls_R_factor_R_free"][0]}')
    validation=ET.parse(gzip.open(DATA/'8zml_validation.xml.gz')).getroot()
    for r in validation.iter('ModelledSubgroup'):
        if r.get('resname')=='A1D8H':
            emit('wwPDB ligand validation: '+str({k:r.get(k) for k in ('chain','rscc','rsr','EDIAm','avgoccu','mogul_bonds_rmsz')}))
    # Superpose independent nucleotide-bound human TNIK (7XZR, nonhydrolyzable ATP analogue ANP)
    # onto 8ZML by common same-residue C-alpha atoms in the ordered kinase core.
    other_path=DATA/'7XZR.cif'
    other=parser.get_structure('7XZR',str(other_path))[0]
    ocif=MMCIF2Dict(str(other_path))
    emit(f'7XZR sequence reference identifiers={ocif["_struct_ref.pdbx_db_accession"]}; kinase coordinate comparison against ANP')
    for chain in ('A','B'):
        fixed={r.id[1]:r for r in model[chain] if r.id[0]==' ' and 'CA' in r}
        moving={r.id[1]:r for r in other[chain] if r.id[0]==' ' and 'CA' in r}
        ids=[j for j in sorted(fixed.keys() & moving.keys()) if 20<=j<=270 and fixed[j].resname==moving[j].resname]
        sup=Superimposer()
        sup.set_atoms([fixed[i]['CA'] for i in ids],[moving[i]['CA'] for i in ids])
        rot,tran=sup.rotran
        drug=[a for r in model[chain] if r.resname=='A1D8H' for a in r if a.element not in ('H','D')]
        nuc=[a for r in other[chain] if r.resname=='ANP' for a in r if a.element not in ('H','D')]
        dp=np.array([a.coord for a in drug]); ap=np.array([a.coord for a in nuc])@rot+tran
        dd=cdist(dp,ap)
        i,j=np.unravel_index(dd.argmin(),dd.shape)
        adenine={'N9','C8','N7','C5','C6','N6','N1','C2','N3','C4'}
        overlaps=[a.name for a,dmin in zip(nuc,dd.min(axis=0)) if a.name in adenine and dmin<2]
        emit(f'chain {chain}: aligned CA={len(ids)} RMSD={sup.rms:.3f} A; drug-ANP min={dd.min():.3f} A ({drug[i].name}-{nuc[j].name}); ANP heavy atoms within 2 A of drug={(dd.min(axis=0)<2).sum()}/{len(nuc)}; adenine atom overlaps={overlaps}')

fit_target_counts(DATA/'GSE150910_gene-level_count_file.csv.gz','lung')
lung_replication()
fit_target_counts(DATA/'GSE301181_raw_counts_All_Samples.txt.gz','fibroblast')
tgfb()
sev6480=severity('GPL6480')
sev14550=severity('GPL14550')
emit(f'GSE47460 platform title-derived subject key overlap={len(sev6480 & sev14550)} among selected UIP/IPF samples')
structure()
OUT.write_text('\n'.join(lines)+'\n')
