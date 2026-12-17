"""Standalone plots built solely from the tabulated observations, structures and experimental maps."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from structures import xyz,drug,read,coords,out,base

ink='#132d41';mut='#aa451f';wt='#195a82';teal='#077465';grey='#506579';grid='#dbe4eb'
mpl.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,
 'font.size':10,'font.family':'DejaVu Sans','text.color':ink,'xtick.color':grey,'ytick.color':grey,'axes.labelcolor':grey,
 'axes.titlecolor':ink,'axes.titleweight':'bold','axes.titlelocation':'left','axes.titlesize':12,'xtick.major.size':0,'ytick.major.size':0,
 'axes.axisbelow':True,'grid.color':grid,'grid.linewidth':.7, 'savefig.facecolor':'white','axes.facecolor':'white'})

def save(fig,name):
    fig.savefig(out/(name+'.png'),dpi=180,bbox_inches='tight',pad_inches=.19)
    plt.close(fig)

def plot_obs():
    df=pd.read_csv(out/'observations.csv');summary=pd.read_csv(out/'summaries.csv');drugtest=pd.read_csv(out/'drug.csv')
    fig=plt.figure(figsize=(11,6.65));gs=fig.add_gridspec(2,4,wspace=.48,hspace=.74,height_ratios=[1,1.12])
    fig.text(.1,.99,'CFTR channel measurements',fontsize=18,fontweight='bold',va='top')
    fig.text(.1,.933,'Circles show the reported observations. Diamonds and bars show means and 95% t intervals.',fontsize=10.5,color=grey)
    def points(ax,k,labels,colors):
        for i,(g,c) in enumerate(zip(labels,colors)):
            y=df.loc[(df.endpoint==k)&(df.group==g),'observation'].abs().to_numpy()
            # jitter deterministically, with no implied connections between endpoints
            j=np.random.default_rng(17).permutation(np.linspace(-.175,.025,len(y)))
            ax.scatter(i+j,y,s=30,edgecolor='white',lw=.5,color=c,alpha=.77,zorder=3)
            r=summary[(summary.endpoint==k)&(summary.group==g)].iloc[0]
            ax.errorbar(i+.18,abs(r['mean']),yerr=r.hi-r['mean'],fmt='D',mfc='white',mew=1.6,color=c,ms=5,capsize=3,lw=1.4,zorder=4)
        ax.set_xticks(range(len(labels)),[g.replace('uM','µM') for g in labels]);ax.set_xlim(-.47,len(labels)-.52);ax.grid(axis='y');ax.tick_params(pad=6)
    for i,(k,title,lower,upper) in enumerate([('Po','Open probability',.18,.53),('i','Current magnitude',.62,.85),('IBI','Interburst interval',25,430),('MBD','Burst duration',94,166)]):
        ax=fig.add_subplot(gs[0,i]);points(ax,k,['WT','F312del'],[wt,mut]);ax.set_title(title,pad=12);ax.set_ylim(lower,upper);ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
    ax=fig.add_subplot(gs[1,0:2]);labels=['Control','10 nM','100 nM','1 uM','10 uM'];points(ax,'VX_Po',labels,[grey]+[mut]*4)
    ax.set_title('F312del open probability with ivacaftor',pad=12);ax.set_ylim(0,.49);ax.set_yticks([0,.1,.2,.3,.4]);
    ax.axhline(summary.loc[(summary.endpoint=='VX_Po')&(summary.group=='Control'),'mean'].item(),ls='--',lw=1,color=grey)
    ax=fig.add_subplot(gs[1,2:]);a=drugtest[drugtest.endpoint=='VX_Po'];y=np.arange(4)[::-1]
    ax.axvline(0,c=ink,lw=1.1);ax.grid(axis='x')
    for j,r in zip(y,a.itertuples()):
        ax.plot([r.lo,r.hi],[j,j],c=mut,lw=2.5,solid_capstyle='round');ax.scatter(r.diff,j,s=42,c=mut,marker='D',edgecolor='white',lw=.9,zorder=3)
    ax.set_yticks(y,labels[1:2]+['100 nM','1 µM','10 µM']);ax.set_ylim(-.65,3.65);ax.set_xlim(-.24,.16);ax.set_xticks([-.2,-.1,0,.1]);ax.set_title('Change from control in open probability',pad=12)
    ax.set_xlabel('Mean difference with pointwise 95% Welch interval',labelpad=8)
    fig.text(.1,.001,'Current and time are in workbook units. Each dose uses the F312del control from the same series.',fontsize=9.5,color=grey)
    fig.subplots_adjust(left=.1,right=.98,top=.842,bottom=.115)
    save(fig,'function')

def plot_maps():
    from scipy.interpolate import RegularGridInterpolator
    fig=plt.figure(figsize=(11.3,6.9));gs=fig.add_gridspec(2,3,width_ratios=[1,1,1.1],wspace=.16,hspace=.28)
    fig.text(.04,.985,'Ivacaftor density in two CFTR constructs retaining Phe312',fontsize=17,fontweight='bold',va='top')
    fig.text(.04,.921,'Each row uses the same section through the ligand position after local protein alignment.',color=grey,fontsize=11)
    df=pd.read_csv(out/'map_comparison.csv');df=df[df.fit_radius==10].set_index('pdb')
    ct=pd.read_csv(out/'contacts.csv');ct=ct[ct.lig=='VX7']
    ccd=read('VX7');bonds=list(zip(ccd['_chem_comp_bond.atom_id_1'],ccd['_chem_comp_bond.atom_id_2']))
    cmap=LinearSegmentedColormap.from_list('density',['#121f37','#1e4366','#1b7d87','#42b09d','#fceeb9'])
    for row,(hp,cp) in enumerate([('6O2P','6MSM'),('8EIQ','8EIO')]):
        lig=drug(coords(read(hp)));q=xyz(lig);center=q.mean(0)
        _,_,basis=np.linalg.svd(q-center,full_matrices=False)
        if (q[0]-center)@basis[0]>0:basis[0]*=-1
        if (q[0]-center)@basis[1]<0:basis[1]*=-1
        qq=(q-center)@basis.T
        pos=dict(zip(lig.label_atom_id,qq))
        ext=(-9,9,-6.1,6.1)
        xx,yy,zz=np.meshgrid(np.linspace(*ext[:2],218),np.linspace(*ext[2:],149),np.linspace(-1,1,9))
        p=np.stack([xx,yy,zz],axis=-1)@basis+center
        for col,pdb in enumerate([hp,cp]):
            ax=fig.add_subplot(gs[row,col]);a=np.load(out/(pdb+'_map.npz'))
            axes=tuple(np.unique(a['x'][:,i]) for i in range(3));vol=a['z'].reshape(tuple(map(len,axes)))
            arr=RegularGridInterpolator(axes,vol,bounds_error=False,fill_value=np.nan)(p).mean(2)
            im=ax.imshow(arr,cmap=cmap,vmin=-.12,vmax=1.,origin='lower',extent=ext,interpolation='bilinear')
            for k,l in bonds:
                if k in pos and l in pos:
                    v=np.stack([pos[k],pos[l]]);ax.plot(v[:,0],v[:,1],color='white',lw=1.2,alpha=.9)
            title='VX7 modeled' if col==0 else 'No VX7 modeled'
            ax.set_title(f'{pdb}   {title}',fontsize=11,pad=8);ax.set_xticks([]);ax.set_yticks([])
            ax.text(.04,.06,f"Core signal  {df.loc[pdb,'core_scaled']:.2f}",fontsize=9.5,transform=ax.transAxes,color='white',bbox=dict(facecolor='#132d41',edgecolor='none',alpha=.85,pad=2))
            ax.plot([5,8],[-4.6,-4.6],color='white',lw=2);ax.text(6.5,-4,'3 Å',ha='center',color='white',size=8)
        ax=fig.add_subplot(gs[row,2]);cn=ct[ct.pdb==hp].set_index('number');idx=[310,311,312,313];y=np.arange(4)[::-1];dist=cn.loc[idx].dmin
        ax.axvspan(0,4.5,color='#e3f2ef');ax.axvline(4.5,c=teal,lw=1,ls='--')
        for j,(n,value) in zip(y,dist.items()):
            c=teal if n==312 else grey
            ax.plot([0,value],[j,j],color=c,alpha=.48,lw=2)
            ax.scatter(value,j,s=58 if n==312 else 35,c=c,edgecolor='white',lw=.7,zorder=3)
            ax.text(value+.32,j,f'{value:.2f}',va='center',fontsize=10,color=c,fontweight='bold' if n==312 else 'normal')
        ax.set_yticks(y,['F310','F311','F312','S313']);ax.set_xticks([0,2,4,6,8]);ax.set_ylim(-.6,3.6);ax.set_xlim(-.1,9.1);ax.grid(axis='x');ax.set_title(f'{hp}   Minimum distance to VX7 (Å)',fontsize=10,pad=7)
    fig.subplots_adjust(left=.04,right=.98,top=.826,bottom=.15)
    cb=fig.colorbar(im,cax=fig.add_axes([.04,.085,.276,.017]),orientation='horizontal',ticks=[0,.5,1]);cb.outline.set_visible(False);cb.ax.tick_params(labelsize=9,pad=4)
    fig.text(.342,.084,'Scaled map density. Local background = 0 and nearby Cα signal = 1.',color=grey,fontsize=9.5)
    fig.text(.04,.013,'White lines project the reference drug pose onto both maps. The shaded region at right marks distances ≤4.5 Å.',color=grey,fontsize=9.5)
    save(fig,'site')

if __name__=='__main__':
    plot_obs();plot_maps()
