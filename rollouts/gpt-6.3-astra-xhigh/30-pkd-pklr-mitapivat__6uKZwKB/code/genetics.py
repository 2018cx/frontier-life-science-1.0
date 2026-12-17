from fetch import *
import xml.etree.ElementTree as ET,json,collections
from Bio import SeqIO
from Bio.Seq import Seq
import numpy as np,pandas as pd
from scipy.stats import fisher_exact
j=json.load(open(get('dna.json','https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr1;start=155289000;end=155302000')))
dna=j['dna'].upper();offset=j['start']+1
model=json.load(open(raw/'pklr.json'));R,L=[str(r.seq) for r in SeqIO.parse(raw/'pklr.fa','fasta')]
rc=lambda s:str(Seq(s).reverse_complement())
proteins=[]
for transcript,protein in [('ENST00000342741',R),('ENST00000392414',L)]:
 t=next(t for t in model['Transcript'] if t['id']==transcript); ex=t['Exon']; assert t['strand']==-1
 positions=[p for e in ex for p in range(e['end'],e['start']-1,-1) if t['Translation']['start']<=p<=t['Translation']['end']]
 seq=''.join(rc(dna[p-offset]) for p in positions); assert str(Seq(seq).translate()).rstrip('*')==protein
 print(transcript,len(ex),'exons; coding bases',len(seq),'exact translation',len(protein), 'exon1',ex[0]['start'],ex[0]['end'], 'N-terminal',protein[:42]);proteins.append((positions,seq,ex))
positions,seq,ex=proteins[0]; indices={p:i for i,p in enumerate(positions)};sp={x for e in ex for x in [e['start']-2,e['start']-1,e['end']+1,e['end']+2]}

def consequence(p,a,b):
 if not a or not b or p<offset or p+len(a)>offset+len(dna):return ('unscored','',None)
 assert dna[p-offset:p-offset+len(a)]==a,(p,a)
 while a and b and a[0]==b[0]: a,b,p=a[1:],b[1:],p+1
 while a and b and a[-1]==b[-1]: a,b=a[:-1],b[:-1]
 sites=set(range(p,p+len(a))) if a else {p,p-1}
 if not sites.issubset(indices):return ('splice2' if sites&sp else 'noncoding_or_boundary','',None)
 i=indices[p+len(a)-1]; assert seq[i:i+len(a)]==rc(a)
 alt=seq[:i]+rc(b)+seq[i+len(a):]; q=str(Seq(alt[:len(alt)//3*3]).translate());z=i//3
 if len(a)!=len(b):
    if (len(a)-len(b))%3:
        stop=q.find('*');return 'frameshift',f'{R[z]}{z+1}fs; stop={stop+1 if stop>=0 else "?"}',z+1
    return 'inframe',f'inframe@{z+1}',z+1
 if z>=len(R): return 'terminal','',None
 typ='syn' if q[z]==R[z] else 'stop' if q[z]=='*' else 'start_loss' if z==0 else 'missense'
 return typ,f'{R[z]}{z+1}{q[z]}',z+1

if __name__=='__main__':
 dx=json.load(open(get('cv_dx.json','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term=C0340968%5Bdisid%5D&retmode=json&retmax=5000')))['esearchresult']; ids=set(dx['idlist']);gene=set(json.load(open(raw/'clinvar_ids.json'))['esearchresult']['idlist']); extra=sorted(ids-gene)
 paths=sorted(raw.glob('cv[0-9]*.xml'))
 if extra:paths.append(get('extra.xml','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&rettype=vcv&retmode=xml&from_esearch=true&id='+','.join(extra)))
 vs=[v for p in paths for v in ET.parse(p).iter('VariationArchive')];assert {v.get('VariationID') for v in vs}==gene|ids
 print('C0340968',len(ids),'gene query',len(gene),'both',len(ids&gene),'outside',extra)
 alleles=[];scvs=[]
 for v in vs:
    vid=v.get('VariationID'); gene_set={e.get('Symbol') for e in v.findall('ClassifiedRecord/SimpleAllele/GeneList/Gene')};tr=v.find('ClassifiedRecord/SimpleAllele'); location=next((x for x in tr.findall('Location/SequenceLocation') if x.get('Accession')=='NC_000001.11' and x.get('positionVCF')),None) if tr is not None else None
    p,a,b=(int(location.get('positionVCF')),location.get('referenceAlleleVCF'),location.get('alternateAlleleVCF')) if location is not None else (0,'','')
    typ,aa,res=consequence(p,a,b) if 'PKLR' in gene_set else ('other','',None)
    alleles.append(dict(id=vid,genes=','.join(sorted(gene_set)) if len(gene_set)<5 else 'many',dx=vid in ids,pos=p,ref=a,alt=b,csq=typ,aa=aa,res=res,hgvs=v.get('VariationName')[:100]))
    for s in v.iter('ClinicalAssertion'):
        maps=[(t.get('TraitType'),t.get('MappingValue'),t.find('MedGen').get('Name'),t.find('MedGen').get('CUI')) for t in v.iter('TraitMapping') if t.get('ClinicalAssertionID')==s.get('ID') and t.find('MedGen') is not None];
        if not any(cui=='C0340968' and typ_=='Disease' for typ_,_,_,cui in maps):continue
        acc=s.find('ClinVarAccession');fd=s.find('.//FamilyData'); zyg=[t.get('Type') for t in s.findall('.//ObservedData/Attribute') if t.get('Type','').endswith('zygote') and int(t.get('integerValue','0'))>0]
        present={r.get('ID') for t in s.findall('.//ObservedIn//Trait') if t.get('ClinicalFeaturesAffectedStatus')=='present' for r in t.findall('XRef')}
        obs=';'.join(dict.fromkeys(name for kind,code,name,cui in maps if kind=='Finding' and code in present))
        scvs.append(dict(id=vid,scv=acc.get('Accession'),org=acc.get('SubmitterName'),origin=s.findtext('.//Origin'),affected=s.findtext('.//AffectedStatus'),method=s.findtext('.//MethodType'),zyg=','.join(zyg) or 'unspecified',features=obs,seg=fd.get('NumFamiliesWithSegregationObserved') if fd is not None else None))
 g=pd.read_csv(tab/'gnomad.tsv',sep='\t');g=g[g.filters=='PASS'].copy();g['freq']=g.AC/g.AN
 v=pd.DataFrame(alleles).merge(g,how='left',on=['pos','ref','alt'],validate='many_to_one');s=pd.DataFrame(scvs).merge(v,on='id');a=s[(s.affected=='yes')&s.genes.str.contains('PKLR')];h=a[a.zyg=='Homozygote'];print('phenotype genes',v[v.dx].genes.value_counts().to_dict());print('SCV affected x method',pd.crosstab(s.method,s.affected).to_string());print('not PKLR',s[~s.genes.str.contains('PKLR')][['id','scv','genes','affected','method']].to_string(index=False));print('affected PKLR SCVs',len(a),'distinct alleles',a.id.nunique(),'labs',a.org.nunique(),'zyg',a.zyg.value_counts().to_dict());print('homozygote origins',h.origin.value_counts().to_dict(),'submitters',h.org.value_counts().to_dict(),'hemolytic anemia',sum(h.features.str.contains('hemolytic anemia',case=False)),'anemia',sum(h.features.str.contains('anemia',case=False)))
 print(a[(a.zyg!='unspecified')|a.features.str.contains('pyruvate kinase')|a.seg.notna()][['id','scv','zyg','csq','aa','AC','AN','freq','nhomalt','seg','features']].to_string(index=False,max_colwidth=65));print('homozygote match',h.freq.count(), 'max',h.freq.max(),'nhomalt',h.nhomalt.sum());print('red-cell PK feature',a[a.features.str.contains('pyruvate kinase')][['scv','origin','aa','features','seg']].to_string(index=False))
 print('predicted consequence spectrum');print(pd.crosstab(v[v.genes.str.contains('PKLR')].csq,v.dx));print('affected allele per consequence',a.drop_duplicates('id').csq.value_counts().to_dict());print('in R exon 1',v[v.dx&v.pos.between(155301296,155301438)][['hgvs','aa','freq']].to_string(index=False))
 snv=lambda d:d[(d.ref.str.len()==1)&(d.alt.str.len()==1)&d.csq.isin(['syn','missense','stop','start_loss'])].drop_duplicates(['pos','ref','alt'])
 g[['csq','aa','res']]=pd.DataFrame([consequence(q.pos,q.ref,q.alt) for q in g.itertuples()],index=g.index);g=snv(g);print('gnomAD common controls',g[g.freq>=.001][['pos','aa','freq','nhomalt']].to_string(index=False)[:700]);
 for name,case in [('all_dx',v[v.dx]),('affected',a),('zyg',a[a.zyg!='unspecified'])]:
    ca=snv(case);ctrl=g.merge(ca[['pos','ref','alt']].assign(remove=True),how='left',on=['pos','ref','alt']).query('remove.isnull()',engine='python');
    for label,co in [('population',ctrl),('rare_only',ctrl[ctrl.freq<.0001])]:
        counts=[[int((d.csq!='syn').sum()),int((d.csq=='syn').sum())] for d in [ca,co]];print(name,label,'non-syn/syn',counts,'two-sided Fisher',fisher_exact(counts))
 print('affected frequently observed',a.drop_duplicates('id').nlargest(5,'freq')[['id','aa','pos','freq','nhomalt','zyg']].to_string(index=False))
 v.to_csv(tab/'variants.tsv',sep='\t',index=False);s.to_csv(tab/'observations.tsv',sep='\t',index=False);g.to_csv(tab/'pop_coding.tsv',sep='\t',index=False)
