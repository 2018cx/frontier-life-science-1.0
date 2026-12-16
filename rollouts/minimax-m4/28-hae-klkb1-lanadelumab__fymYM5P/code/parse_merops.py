#!/usr/bin/env python3
import re,html,json,os
import pandas as pd, numpy as np
from html.parser import HTMLParser
ROOT='/app/analysis'
AA={'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G','His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S','Thr':'T','Trp':'W','Tyr':'Y','Val':'V'}
PROT={'S01.212':('KLKB1','plasma kallikrein'),'S01.213':('F11','factor XIa'),'S01.211':('F12','factor XIIa'),'S01.233':('PLG','plasmin'),'S01.217':('F2','thrombin'),'S01.216':('F10','factor Xa'),'S01.214':('F9','factor IXa'),'S01.215':('F7','factor VIIa')}
class TableParser(HTMLParser):
    def __init__(self,target_summary=None):
        super().__init__();self.target=target_summary;self.table_depth=0;self.capture=False;self.rows=[];self.row=None;self.cell=None;self.cell_classes=[];self.in_td=False
    def handle_starttag(self,tag,attrs):
        a=dict(attrs)
        if tag=='table':
            if self.target is None and self.table_depth==0:
                self.capture=True
            elif self.target is not None and a.get('summary')==self.target:
                self.capture=True
            self.table_depth+=1
        elif self.capture and tag=='tr':self.row=[]
        elif self.capture and tag in ('td','th') and self.row is not None:
            self.cell=[];self.cell_classes=[];self.in_td=True
        elif self.capture and tag=='span' and self.in_td:
            self.cell_classes.append(a.get('class',''))
    def handle_endtag(self,tag):
        if tag in ('td','th') and self.capture and self.in_td:
            self.row.append({'text':' '.join(''.join(self.cell).split()),'classes':self.cell_classes});self.cell=None;self.in_td=False
        elif tag=='tr' and self.capture and self.row is not None:
            if self.row:self.rows.append(self.row)
            self.row=None
        elif tag=='table':
            self.table_depth-=1
            if self.table_depth==0:self.capture=False
    def handle_data(self,data):
        if self.capture and self.in_td:self.cell.append(data)

def parse_matrix(mid):
    p=TableParser('matrix');p.feed(open(f'{ROOT}/merops_{mid}_summary.html').read())
    rows=[]
    for r in p.rows:
        if len(r)>=9 and r[0]['text'] in AA:
            rows.append([r[0]['text']]+[int(x['text']) if x['text'].isdigit() else 0 for x in r[1:9]])
    cols=['P4','P3','P2','P1','P1prime','P2prime','P3prime','P4prime']
    d=pd.DataFrame(rows,columns=['aa3']+cols);d.insert(0,'aa',d.aa3.map(AA));d.insert(0,'merops_id',mid);d.insert(1,'gene',PROT[mid][0])
    return d

def parse_substrates(mid):
    p=TableParser(None);p.feed(open(f'{ROOT}/merops_{mid}_substrates.html').read())
    rows=[]
    for r in p.rows:
        texts=[x['text'] for x in r]
        if len(texts)>=17 and texts[0] not in ('Substrate',''):
            # identify header-free data rows
            rows.append(dict(merops_id=mid,gene=PROT[mid][0],substrate=texts[0],uniprot=texts[1],substrate_range=texts[2],cleavage_site=texts[3],
                             cleavage_type_classes='|'.join(r[4]['classes']),cleavage_type=texts[4],evidence_classes='|'.join(r[5]['classes']),evidence=texts[5],P4=texts[6],P3=texts[7],P2=texts[8],P1=texts[9],P1prime=texts[10],P2prime=texts[11],P3prime=texts[12],P4prime=texts[13],reference=texts[14],cutdb=texts[15],mernum=texts[16]))
    return pd.DataFrame(rows)

def main():
    mats=[];subs=[]
    for mid in PROT:
        try:mats.append(parse_matrix(mid))
        except Exception as e:print('matrix fail',mid,e)
        try:subs.append(parse_substrates(mid))
        except Exception as e:print('substrate fail',mid,e)
    M=pd.concat(mats,ignore_index=True);S=pd.concat(subs,ignore_index=True)
    M.to_csv(f'{ROOT}/tables/merops_specificity_matrix.tsv',sep='\t',index=False);S.to_csv(f'{ROOT}/tables/merops_substrates.tsv',sep='\t',index=False)
    print('matrix rows',len(M),'substrate rows',len(S));print(S.groupby('gene').size().to_string())
    # P1 summaries
    rows=[]
    for (mid,g),d in M.groupby(['merops_id','gene']):
        p1=d.set_index('aa')['P1'];tot=p1.sum();top=p1.sort_values(ascending=False)
        rows.append(dict(merops_id=mid,gene=g,total_P1=tot,R=p1.get('R',0),K=p1.get('K',0),R_plus_K_fraction=(p1.get('R',0)+p1.get('K',0))/tot if tot else np.nan,top_P1=','.join(f'{a}:{n}' for a,n in top.head(3).items() if n),total_all_positions=int(d[[c for c in M.columns if c.startswith('P')]].to_numpy().sum())))
    P=pd.DataFrame(rows);P.to_csv(f'{ROOT}/tables/merops_p1_summary.tsv',sep='\t',index=False);print('\n',P.to_string(index=False))
    # cosine similarity of normalized position profiles
    cols=['P4','P3','P2','P1','P1prime','P2prime','P3prime','P4prime'];vec={}
    for (mid,g),d in M.groupby(['merops_id','gene']):
        x=d[cols].to_numpy(dtype=float);x=x/np.maximum(x.sum(axis=0,keepdims=True),1);vec[g]=x.ravel()
    genes=list(vec);sim=[]
    for a in genes:
        for b in genes:
            sim.append(dict(gene_a=a,gene_b=b,cosine=float(np.dot(vec[a],vec[b])/(np.linalg.norm(vec[a])*np.linalg.norm(vec[b])))))
    pd.DataFrame(sim).to_csv(f'{ROOT}/tables/merops_specificity_cosine.tsv',sep='\t',index=False)
    print('\nKLKB1 similarities');print(pd.DataFrame(sim).query("gene_a=='KLKB1'").sort_values('cosine',ascending=False).to_string(index=False))
    # kininogen rows
    k=S[S.uniprot.isin(['P01042','P01044','P01045'])];k.to_csv(f'{ROOT}/tables/merops_kininogen_cleavages.tsv',sep='\t',index=False)
    print('\nKininogen cleavages');print(k.to_string(index=False,max_colwidth=80))
if __name__=='__main__':main()
