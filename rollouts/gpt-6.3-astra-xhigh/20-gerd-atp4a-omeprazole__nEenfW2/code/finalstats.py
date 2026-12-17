from common import *
import pandas as pd,numpy as np
from scipy.stats import t, fisher_exact,binomtest
from statsmodels.stats.proportion import confint_proportions_2indep
import openpyxl,gemmi
from Bio import Align,SeqIO
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors as md
from scipy.spatial.distance import cdist
from scipy.spatial import cKDTree
from crop import crop,fitz,Image,ImageDraw

def cells():
 d=pd.read_csv(tab/'0d3807.csv.gz');d=d[d.disease=='normal'].copy();d['pc']=d.cell_type=='parietal cell';d['AB']=(d.ATP4A>0)&(d.ATP4B>0);d['independent']=(d[['KCNQ1','KCNE2','CLIC6','SLC26A7']]>0).sum(axis=1)>=2
 gs='ATP4A ATP4B HRH2 CCKBR CHRM3 ATP1A1 ATP12A MUC5AC PGC GAST'.split()
 def stats(f):
  return pd.Series(dict(n=len(f),nAB=int(f.AB.sum()),ABpercent=100*f.AB.mean(),**{a:100*(f[a]>0).mean() for a in gs},**{a+'_CPM':1e6*f[a].sum()/f.depth.sum() for a in gs}))
 for k in ['cell_type','pc','independent',['sample_category','pc'],['donorID_unified','pc']]:
  v=d.groupby(k).apply(stats,include_groups=False);v.to_csv(tab/('cells_'+str(k).replace(' ','')+'.csv'))
  if k=='cell_type': print(v[['n','nAB','HRH2','CCKBR','CHRM3','ATP4A_CPM','ATP4B_CPM']].round(2).to_string())
  elif k==['donorID_unified','pc']:
   a=v.xs(True,level=1);b=v.xs(False,level=1);ix=a[(a.n>=10)&(b.n.reindex(a.index)>=20)].index;print('donors',len(ix));
   for g in ['ATP4A_CPM','ATP4B_CPM','ATP1A1_CPM','MUC5AC_CPM','ABpercent']:
    u=a.loc[ix,g];w=b.loc[ix,g]; print(g,'higher',sum(u>w),'median paired levels',np.median(u),np.median(w),'paired difference',np.median(u-w),'sign',binomtest(sum(u>w),sum(u!=w)).pvalue)
  else:print(v.iloc[:,:13].round(3).to_string())
 pc=d[d.pc]; print('triple receptors',((pc[['HRH2','CCKBR','CHRM3']]>0).all(axis=1)).sum(),'on AB+', (pc[pc.AB][['HRH2','CCKBR','CHRM3']]>0).sum().to_dict())
 z=pd.read_csv(tab/'9ba037.csv.gz');z=z[z.assay.str.contains('10x')].copy();z['AB']=(z.ATP4A>0)&(z.ATP4B>0);print('TSP',z.groupby(['donor_id',z.cell_type=='epithelial cell']).AB.agg(['sum','size']))

def trials():
 rows=[]
 for n in ['01077076','00765206','00674115','01122160','01499368','00838682']:
  j=json.loads((raw/('NCT'+n+'.json')).read_text());p=j['protocolSection'];o=j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][0];rows.append(dict(nct=n,design=p['designModule']['designInfo'],arm=p['armsInterventionsModule']['armGroups'],outcome={k:v for k,v in o.items() if k!='analyses'}));print(n,o['title'],o['timeFrame'],o['paramType']);
  groups={g['id']:g['title'] for g in o['groups']};ns={i['groupId']:int(i['value']) for i in o['denoms'][0]['counts']};ms=o['classes'][-1 if n in ['00765206','00674115'] else 0]['categories'][0]['measurements'];print([(groups[a['groupId']],ns[a['groupId']],a['value'],a.get('spread')) for a in ms]);v=np.array([float(a['value']) for a in ms]);N=np.array([ns[a['groupId']] for a in ms]);
  if n in ['01077076','01122160']:
   sd=np.array([float(a['spread']) for a in ms]);delta=v[-2]-v[-1];worst=t.ppf(.975,N[-1]-1)*sum(sd[-2:])/np.sqrt(N[-1]);print('plain-minus-placebo',delta,'conservative 95% paired t sensitivity',delta-worst,delta+worst)
  if n in ['01499368','00838682']:
   flow=j['resultsSection']['participantFlowModule'];print(flow['periods'][0]['milestones'][:2]);
   for i in range(len(ms)-1):
    a,b,c,d=int(v[-1]),int(N[-1]),int(v[i]),int(N[i]);print('risks, diff, Newcombe 95%, Fisher',a/b,c/d,a/b-c/d,confint_proportions_2indep(a,b,c,d,method='newcomb',compare='diff'),fisher_exact([[a,b-a],[c,d-c]]).pvalue)
 (tab/'outcomes.json').write_text(json.dumps(rows,indent=2))

def ions():
 w=openpyxl.load_workbook(next(raw.glob('41467*xlsx')),read_only=True,data_only=True);rs=[]
 for s in ['gHKA_WT','NKA_WT','ngHKA_WT']:
  data=list(w[s].values);print(s,data[2][4:27]);
  for row in data[3:11]:
   for k,v in zip(data[2][4:27],row[4:27]):
    if type(k) in (int,float) and type(v) in (int,float):rs.append([s,row[2],k,v,v-row[4]])
 df=pd.DataFrame(rs,columns=['enzyme','Na','K','U_h','minus_zero_K']);df.to_csv(tab/'ions.csv',index=False);print(df[df.K.isin([0,1,5,20,30])&df.Na.isin([0,100])].round(4).to_string(index=False))

def structures():
 ss=[]
 for fn in raw.glob('*.cif'):
  b=gemmi.cif.read_file(str(fn)).sole_block();refs=list(b.find_values('_struct_ref.pdbx_db_accession'));ids=list(b.find_values('_chem_comp.id'));names=list(b.find_values('_chem_comp.name'));ss.append((fn.stem,','.join(refs),','.join(f'{i}={n}' for i,n in zip(ids,names) if i not in 'ALA GLY ARG HIS LYS ASP GLU VAL ILE THR SER LEU PHE TYR TRP PRO CYS MET GLN ASN HOH'.split())))
 pd.DataFrame(ss,columns=['pdb','accessions','compounds']).sort_values('pdb').to_csv(tab/'ligands.tsv',sep='\t',index=False)
 a=Align.PairwiseAligner(mode='global',match_score=2,mismatch_score=-1,open_gap_score=-10,extend_gap_score=-.5)
 seq={p.stem:str(SeqIO.read(p,'fasta').seq) for p in raw.glob('*.fasta')}
 for i,j in [('P19156','P20648'),('P27112','P20648'),('P09626','P20648'),('P18434','P51164'),('P19156','P05023')]:
  al=a.align(seq[i],seq[j])[0];m={u+1:v+1 for u,v in al.indices.T if min(u,v)>=0};ident=sum(seq[i][u-1]==seq[j][v-1] for u,v in m.items());print(i,j,ident,len(m),ident/len(m),[(x,seq[i][x-1],int(m[x]),seq[j][m[x]-1]) for x in [321,813,822,892] if x in m])
 for f in ['omeprazole','omeprazole sulfenamide','SCH28080','8WX','HKT','vonoprazan']:
  mol=Chem.MolFromMolFile(str(raw/(f+'.sdf'))); print(f,mol.GetProp('_Name'),md.CalcMolFormula(mol),Chem.MolToSmiles(mol),Chem.MolToInchiKey(mol))
 for id,lig in [('5YLU','HKT'),('5YLV','8WX'),('6JXH','K')]:
  st=gemmi.read_structure(str(raw/(id+'.cif')));m=st[0];alpha=m[0];beta=m[1];
  def xyz(res):return np.array([list(a.pos) for r in res for a in r if not a.is_hydrogen()])
  print(id,'alpha beta heavy atom pairs <4A',cKDTree(xyz(alpha)).count_neighbors(cKDTree(xyz(beta)),4));
  for r in [r for ch in m for r in ch if r.name==lig]:
   ds=sorted([(min(cdist([list(x['SG'][0].pos)],xyz([r]))[0]),x.seqid.num) for x in alpha if x.name=='CYS' and len(x['SG'])]);print(id,lig,r.seqid.num,[(n,round(float(d),2))for d,n in ds[:4]]);
   if id=='6JXH':print('O within 3.3',[(str(x.seqid),x.name,at.name,round(at.pos.dist(r[0].pos),2)) for x in alpha for at in x if at.element.name=='O' and at.pos.dist(r[0].pos)<3.3]);

def images():
 D=base/'figures';im=Image.new('RGB',(1750,1900),'white');draw=ImageDraw.Draw(im)
 for f,p,b,n,k,x,y in [('104_2_91',5,(.055,.74,.945,.966),'pairC',2.4,0,0),('104_4_325',8,(.065,.075,.495,.696),'flux',2.88,1100,0),('92_2_105',4,(.15,.392,.819,.781),'rabbit2',2.4,0,410),('92_2_105',5,(.13,.086,.84,.921),'table2',2.1,826,630),('102_6_389',5,(.07,.103,.498,.675),'dtt',2.65,0,1110)]:
  a=crop(f,p,b,n,k);print(n,a.size);im.paste(a,(x,y))
 im.save(D/'measure.png')
 for f in ['104_2_91','104_4_325','102_6_389']:
  doc=fitz.open(raw/(f+'.pdf'))
  for p in doc:
   for b in p.get_text('blocks'):
    s=' '.join(b[4].split());
    if re.match('(Intact vesicles|[0-9.]+ mM acridine|Drugs were|Rats were|Fig. 8 Effect|[Aa]cridine|Experiments [ABC]|Experiment [ABC]|Values are)',s) and not re.search('[ぁ-んァ-ン一-龥]',s):print(f,p.number+1,s[:500])
for fn in [cells,trials,ions,structures,images]:
 try:fn()
 except Exception as e:
  import traceback;traceback.print_exc()
