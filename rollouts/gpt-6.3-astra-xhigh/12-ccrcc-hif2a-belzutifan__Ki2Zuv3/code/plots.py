"""Report graphics: only workbook observation cells, deposited coordinates, and own computed outputs."""
from coords import *
import pandas as pd,openpyxl as xl
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib import ticker
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.edgecolor':'#bad0dd','axes.titleweight':'bold','axes.titlelocation':'left','axes.titlepad':14,'xtick.color':'#364b60','ytick.color':'#223a4e','axes.labelcolor':'#364b60','text.color':'#152b43','axes.labelpad':8,'axes.titlesize':12,'xtick.major.size':0,'ytick.major.size':0,'legend.frameon':False})
blue,teal,orange,slate='#355a9e','#007868','#bf4c19','#586779'
def save(fig,stem):
    fig.savefig(out/(stem+'.png'),dpi=200,facecolor='white',bbox_inches='tight',pad_inches=.17)
    plt.close(fig)

def workbook():
    w=xl.load_workbook(raw/'A.xlsx')['Figure 1'];t=pd.read_csv(out/'A1J.tsv',sep='\t');conds=list(dict.fromkeys(t.condition));fig,(ax,bx)=plt.subplots(1,2,figsize=(11.2,3.8),gridspec_kw={'wspace':.4})
    for axis in (ax,bx):
        axis.set_axisbelow(True);axis.grid(axis='x',color='#e5edf1',lw=.8);axis.axvline(1,ls='--',c='#b5c5ce',lw=1);axis.set_xticks(np.arange(0,1.21,.2));axis.set_xlim(-.02,1.18);axis.set_yticks(range(5),conds);axis.set_ylim(4.5,-.5)
    for i,(name,col,sym) in enumerate([('786-O',teal,'o'),('A498',blue,'s'),('HKC8',slate,'^')]):
        x=t[t.model==name].ratio.values;y=np.arange(5)+.19*(i-1)
        ax.scatter(x,y,color=col,s=40,marker=sym,zorder=3,label=name)
    ax.set_title('A   Guide effects across models  ·  1J');ax.set_xlabel('Group mean / same-model sgCtrl mean');ax.legend(loc='lower left',bbox_to_anchor=(-.05,1.0),ncol=3,fontsize=9,handletextpad=.1,columnspacing=1.2,borderaxespad=0)
    for i,(col,start,lab) in enumerate([(slate,2,'Empty vector'),(orange,5,'WT HIF-2α')]):
        for k,r in enumerate(range(8,13)):
            vals=[w.cell(r,j).value for j in range(start,start+3)];y=k+(i-.5)*.32
            bx.scatter(vals,y+np.array([-.05,.05,0]),edgecolors=col,facecolors='white',s=30,lw=1.15,zorder=3)
            bx.plot(np.mean(vals),y,marker='|',ms=12,mew=2.4,color=col,zorder=4,label=lab if not k else None)
    bx.set_title('B   Partial rescue in 786-O  ·  1L');bx.set_xlabel('Workbook value   (open dots: entries; bars: means)');bx.legend(loc='lower left',bbox_to_anchor=(-.05,1.0),ncol=2,fontsize=9,handletextpad=.2,borderaxespad=0)
    for axis in (ax,bx):axis.title.set_y(1.09);axis.set_title(axis.get_title(loc='left'),y=1.09)
    save(fig,'rescue')

def pocket():
    fig,(ax,bx)=plt.subplots(1,2,figsize=(11.4,4.0),gridspec_kw={'wspace':.32,'width_ratios':[1.1,1.]})
    ref=xyz(ligand('7w80'));origin=ref.mean(0);_,__,v=np.linalg.svd(ref-origin,full_matrices=False)
    project=lambda z:(z-origin)@v[:2].T
    for p,color,lw,ms in [('5tbm',blue,3.8,28),('7w80',orange,1.8,11)]:
        mol=ccd_mol(pairs[p][1],ligand(p));xyz_p=fit(p,'7w80')[2](mol.GetConformer().GetPositions());x=project(xyz_p)
        for b in mol.GetBonds():
            i,j=b.GetBeginAtomIdx(),b.GetEndAtomIdx();ax.plot(*x[[i,j]].T,color=color,lw=lw,alpha=.87,zorder=3 if p=='7w80' else 1)
        ax.scatter(*x.T,s=ms,facecolors='white',edgecolors=color,linewidth=1,zorder=4 if p=='7w80' else 2)
    ax.set_aspect('equal',adjustable='datalim');ax.axis('off');ax.margins(.13,.21)
    ax.legend(handles=[Line2D([0],[0],lw=2,c=orange,label='7W80 · mouse / belzutifan'),Line2D([0],[0],lw=3,c=blue,label='5TBM · human / PT2385')],ncol=1,loc='lower center',bbox_to_anchor=(.5,-.17),fontsize=9.5)
    ax.set_title('A   Observed ligands after protein alignment',y=1.03)
    df=pd.read_csv(out/'conformations.tsv',sep='\t');df=df[df.fit=='global']
    labels=['7W80  mouse','5TBM  human','5UFP  human','3F1P  human','9OF0  human','1P97  human','2A24  human']
    bx.set_yticks(range(7),labels);bx.set_ylim(6.6,-.6);bx.set_xlim(0,3.7);bx.axvspan(0,2,color='#fcebe4',zorder=-2);bx.axvline(2,color=orange,lw=1,ls='--');bx.grid(axis='x',color='#dfe6ee');bx.set_axisbelow(True)
    for i,(p,c) in enumerate(zip(['7w80','5tbm','5ufp','3f1p','9of0','1p97','2a24'],[orange,blue,blue,slate,slate,slate,slate])):
        x=df[df.pdb==p].M252.values
        jitter=np.zeros(1) if len(x)==1 else .38*((np.arange(len(x))*7)%len(x)/(len(x)-1)-.5)
        bx.scatter(x,i+jitter,s=55 if len(x)==1 else 19,marker='D' if i==0 else 'o',color=c,edgecolor='white',lw=.55,zorder=3)
    bx.set_xlabel('Minimum Met252–belzutifan distance (Å)');bx.set_title('B   Same pose, different protein shapes',y=1.03)
    bx.text(.08,.99,'Severe overlap',va='top',ha='left',transform=bx.transAxes,fontsize=9,color=orange)
    save(fig,'pocket')
if __name__=='__main__':workbook();pocket()
