"""Rebuild the article figures from the first run and exploratory sensitivity archives."""
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

ROOT=Path(__file__).resolve().parents[1]
out=ROOT/'figures'
out.mkdir(exist_ok=True)
with ZipFile(ROOT/'resources'/'Cytometry_Part_A_aggregates.zip') as z:
    def read(n):
        t=pd.read_csv(z.open(n+'.csv'),keep_default_na=False,na_values=[''])
        return t[(t.cohort=='R2')&(t.denominator=='parent_count')].copy()
    data=read('summary')
    gaps=read('sensitivity_summary')
    bridge=read('bridge_summary')
ink='#172f42'
grey='#516474'
teal='#00766f'
blue='#315e9e'
orange='#b65013'
light='#dae3e9'
mpl.rcParams.update({'font.size':8.7,'font.family':'DejaVu Sans','text.color':ink,'axes.labelcolor':ink,
    'axes.spines.top':False,'axes.spines.right':False, 'axes.spines.left':False,
    'axes.spines.bottom':False,'axes.edgecolor':grey,'axes.titleweight':'bold',
    'xtick.color':grey,'ytick.color':grey,'xtick.labelsize':8.2,'ytick.labelsize':8.2,
    'axes.labelsize':8.6,'axes.titlesize':9.7,'legend.fontsize':8.2,'xtick.major.size':0,
    'ytick.major.size':0,'axes.axisbelow':True,'pdf.fonttype':42,'savefig.dpi':375,
    'axes.unicode_minus':True,'pdf.compression':8,'legend.frameon':False})
def save(fig,file):
    fig.savefig(out/(file+'.pdf'),metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)
def grid(ax,axis='y'):
    ax.grid(axis=axis,color=light,linewidth=.65)
def title(ax,s):
    ax.set_title(s,loc='left',pad=9)
def key(marker,color,label,linestyle='-'):
    return Line2D([],[],lw=1.45,marker=marker,ms=4.5,color=color,label=label,ls=linestyle)
markers=['CD28','CD27','PD1']
pairs=['CD27⁺ CD28⁺','CD57⁺ CD27⁺','CD57⁺ PD-1⁺']
col=[teal,orange,blue]
syms=['o','s','^']

from synthetic_figure import draw
draw(out/'fig1_examples.pdf')

fig,axs=plt.subplots(1,2,figsize=(6.56,3.10))
fig.subplots_adjust(left=.086,right=.965,bottom=.293,top=.84,wspace=.28)
for idx,ax in enumerate(axs):
    grid(ax)
    title(ax,['A   Concordant pairs remaining','B   Percentage of orders retained'][idx])
    for j,b in enumerate(markers):
        t=gaps.query("parent=='CD8' and partition=='none' and record_type=='gap' and marker_B==@b").sort_values('cut_pp')
        assert len(t)==6
        y=t.same_order.to_numpy() if idx==0 else t.D.to_numpy()*100
        ax.plot(np.arange(6),y,ls=['-','--','-.'][j],lw=1.65,marker=syms[j],ms=4.6,color=col[j])
        ax.text(5.23,y[-1],f'{y[-1]:,.0f}' if idx==0 else f'{y[-1]:.1f}%',ha='left',va='center',color=col[j],fontsize=8)
    ax.set(xlim=(-.16,6.5),xticks=np.arange(6),xticklabels=['0','0.1','0.5','1','2','5'])
    ax.set_xlabel('Observed gap threshold (pp)',labelpad=5)
axs[0].set(ylim=(-50,1350),yticks=[0,300,600,900,1200])
axs[0].yaxis.set_major_formatter(FuncFormatter(lambda v,i: f'{v:,.0f}'))
axs[1].set(ylim=(-5,104),yticks=np.arange(0,101,20))
fig.legend(handles=[key(m,c,l,a) for m,c,l,a in zip(syms,col,pairs,['-','--','-.'])],
           ncol=3,loc='lower center',bbox_to_anchor=(.5,.01))
save(fig,'figS1_gaps')

fig,axs=plt.subplots(1,2,figsize=(6.56,3.77))
fig.subplots_adjust(left=.255,right=.975,bottom=.244,top=.87,wspace=.21)
parts=['CD45_4','CCR7_4','tree_depth2']
symbols=['s','^','o']
colors=[orange,blue,teal]
ticks=[6,5,4,2.7,1.7,.7]
for ix,ax in enumerate(axs):
    grid(ax,'x')
    ax.axvline(0,color=grey,lw=.9)
    title(ax,['A   Exact counts','B   Disjoint samples'][ix])
    ax.set(ylim=(.16,6.47),yticks=ticks,yticklabels=[],
           xlim=((-1.4,13.4) if ix==0 else (-33,6)))
    ax.axhline(3.35,color=light,lw=.8)
    ax.set_xticks([0,3,6,9,12] if ix==0 else [-30,-20,-10,0,5])
    for j,part in enumerate(parts):
        change=[]
        for parent in ('CD8','CD4'):
            for b in markers:
                t=data[(data.parent==parent)&(data.marker_B==b)].set_index('partition')
                val='exact_resolved' if ix==0 else 'split_mean_correct'
                change.append(100*(t.at[part,val]-t.at['none',val])/t.at['none','same_order'])
        yy=np.asarray(ticks)+(.21-j*.21)
        ax.hlines(yy,0,change,color=colors[j],lw=1.15,alpha=.85)
        ax.scatter(change,yy,marker=symbols[j],s=19,color=colors[j],zorder=3)
    ax.set_xlabel('Change in retention (pp)',labelpad=5)
for y,label in zip(ticks,pairs+pairs):
    axs[0].text(-.035,y,label,va='center',ha='right',transform=axs[0].get_yaxis_transform(),fontsize=8.3)
for label,y in [('CD8⁺',5),('CD4⁺',1.7)]:
    axs[0].text(-.615,y,label,va='center',ha='center',rotation=90,transform=axs[0].get_yaxis_transform(),fontsize=8.7,weight='bold')
fig.legend(handles=[key(m,c,l,'') for m,c,l in zip(symbols,colors,['CD45 quartiles','CCR7 quartiles','R1 tree'])],
           ncol=3,loc='lower center',bbox_to_anchor=(.5,.016),columnspacing=1.25,handletextpad=.35)
save(fig,'figS2_strata')

fig,axs=plt.subplots(2,3,figsize=(6.56,4.94))
fig.subplots_adjust(left=.112,right=.983,top=.905,bottom=.188,hspace=.56,wspace=.19)
for j,b in enumerate(markers):
    g=bridge.query("parent=='CD8' and partition=='none' and marker_B==@b").sort_values('percent_joint')
    p=g[g.design=='combined']
    subset=g[g.design=='joint_subset_alone']
    v=g[g.design.isin(['split','combined','joint'])]
    a=axs[0,j]
    grid(a)
    title(a,chr(65+j)+'   '+pairs[j])
    a.set(xlim=(-1.9,42),ylim=(-4,104),yticks=[0,25,50,75,100],xticks=[0,5,10,20,40])
    a.plot(v.percent_joint,100*v.correct_fraction_concordant,color=teal,lw=1.6,marker='o',ms=4)
    a.plot(subset.percent_joint,100*subset.correct_fraction_concordant,color=blue,lw=1.25,ls='--',
           marker='s',mfc='white',ms=4)
    if j==0:a.set_ylabel('Orders retained (%)')
    else:a.set_yticklabels([])
    ax=axs[1,j]
    grid(ax)
    title(ax,chr(68+j)+'   Net change')
    ax.set(xticks=[0,1,2],xticklabels=['5','10','20'],xlim=(-.56,2.56),
           ylim=(-5.4,21.7),yticks=[-5,0,5,10,15,20])
    if j==0:ax.set_ylabel('Change (pp)')
    else:ax.set_yticklabels([])
    ax.axhline(0,lw=.8,color=grey)
    scale=100/p.same_order
    y=p.delta_vs_joint_only*scale
    ax.bar(np.arange(3),p.info_gain*scale,width=.51,color='#92c9c1')
    ax.bar(np.arange(3),p.allocation_effect*scale,width=.51,color='#e9ae87')
    ax.scatter(np.arange(3),y,s=23,marker='D',facecolor=ink,edgecolor='white',lw=.45,zorder=4)
fig.text(.551,.107,'Parent cells measured for both markers (%)',ha='center',fontsize=8.7)
from matplotlib.patches import Patch
fig.legend(handles=[key('o',teal,'Original procedure'),key('s',blue,'Joint subset only','--'),
    Patch(facecolor='#92c9c1',label='Margin gain'),Patch(facecolor='#e9ae87',label='Allocation cost'),
    key('D',ink,'Net','')],loc='lower center',bbox_to_anchor=(.5,.01),ncol=5,
    handlelength=1.5,handletextpad=.39,columnspacing=1.1,fontsize=7.75)
save(fig,'figS3_overlap')

# Secondary, exploratory R2 analysis. Each comparison is against the same
# joint subset within the same target and mask, including the 80/10/10 rows.
with ZipFile(ROOT/'resources'/'Cytometry_overlap_stage1_aggregates.zip') as z:
    paired = pd.read_csv(z.open('paired_comparisons.csv'))
r2=paired.query("group=='R2' and parent=='CD8' and overlap_pct==20")
methods=['equal_original','equal_signs','direct80_original','direct80_signs']
rowlabels=['Equal','Equal + quadrants','80/10/10','80/10/10 + quadrants']
assert len(r2)==12
fig=plt.figure(figsize=(6.56,4.32))
a=fig.add_axes([.278,.124,.323,.783])
b=fig.add_axes([.736,.124,.250,.783])
a.set(ylim=(-.65,15.94),xlim=(-31.2,12.9),yticks=[],xticks=[-30,-20,-10,0,10])
b.set(ylim=a.get_ylim(),xlim=(0,30),yticks=[],xticks=[0,10,20,30])
grid(a,'x')
a.axvline(0,color=ink,lw=.85)
a.set_xlabel('Mean change in correct orders',labelpad=5,fontsize=8.05)
b.set_xlabel('Number of masks',labelpad=5,fontsize=8.05)
fig.text(.011,.956,'A   Change from the joint subset alone',color=ink,weight='bold',fontsize=9.2)
fig.text(.733,.956,'B   Paired masks',color=ink,weight='bold',fontsize=9.2)
pal=[teal,'#c4d0d8',orange]
fig.legend(handles=[Patch(facecolor=c,label=l) for c,l in zip(pal,['More','Same','Fewer'])],
           loc='upper right',bbox_to_anchor=(1.002,.952),ncol=3,handlelength=.85,handletextpad=.32,
           borderaxespad=0.,columnspacing=.85,fontsize=7.30)
for i,colname in enumerate(markers):
    u=r2[r2.marker_B==colname].set_index('method')
    y0=13.90-i*5.59
    a.text(-.826,y0+.97,pairs[i],transform=a.get_yaxis_transform(),weight='bold',color=ink,va='center',fontsize=8.65)
    if i>0:
        a.plot([-.825,2.19],[y0+1.69]*2,transform=a.get_yaxis_transform(),clip_on=False,color=light,lw=.75)
    for k,method in enumerate(methods):
        row=u.loc[method]
        y=y0-1.03*k
        a.text(-.826,y,rowlabels[k],transform=a.get_yaxis_transform(),va='center',fontsize=7.95)
        d=row.sum_delta/row.masks
        assert abs(row.delta_vs_subset-d)<1e-9
        c=teal if d>=0 else orange
        a.hlines(y,min(0,d),max(0,d),color=c,lw=1.65)
        a.plot(d,y,'o' if d>=0 else 's',color=c,ms=4.15,zorder=5)
        a.text(1.283,y,f'{d:+.2f}'.replace('-','−'),transform=a.get_yaxis_transform(),ha='right',
               va='center',color=c,fontsize=8.1,weight='normal')
        left=0
        for n,shade in zip([row.masks_better,row.masks_same,row.masks_worse],pal):
            if n:
                b.barh(y,n,height=.72,left=left,color=shade,linewidth=0)
                if n>=1:
                    b.text(left+n/2,y,str(int(n)),va='center',ha='center',
                           color=ink if shade==pal[1] else 'white',fontsize=7.0 if n>1 else 5.25,weight='bold')
                left+=n
        assert left==30
save(fig,'figS4_sensitivity')
