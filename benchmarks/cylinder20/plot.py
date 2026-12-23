#!/usr/bin/env python3
"""Offline plotting from validated results. No scheduler or solver required."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator,ScalarFormatter,NullLocator
out=Path(__file__).resolve().parent/'results'
data=list(csv.DictReader((out/'median.csv').open()))
if not data:raise SystemExit('No verified timings yet')
methods=['RK4','GMRES','DPLUR']
colors={1:'#343b49',2:'#0073b5',4:'#d45100',8:'#00836e'}
symbols={1:'o',2:'s',4:'^',8:'D'}
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','axes.edgecolor':'#a2b5c8',
    'axes.labelcolor':'#243951','text.color':'#243951','xtick.color':'#344c65','ytick.color':'#344c65',
    'pdf.fonttype':42,'axes.spines.right':False,'axes.spines.top':False,'lines.linewidth':1.7})
def save(fig,key):
    for ext in ['png','pdf']:fig.savefig(out/(key+'.'+ext),dpi=220,bbox_inches='tight',facecolor='white')
    plt.close(fig)
def ticks(ax,where,values):
    getattr(ax,'set_'+where+'scale')('log',base=2)
    axis=getattr(ax,where+'axis')
    axis.set_major_locator(FixedLocator(values))
    axis.set_major_formatter(ScalarFormatter())
    axis.set_minor_locator(NullLocator())
def frame(ax,title):
    ax.set_title(title,weight='bold',pad=12)
    ax.grid(True,color='#dde7f0',lw=.8)
    ax.set_axisbelow(True)
def runs(m):return {r['trial']:r for r in data if r['method']==m}
fig,axes=plt.subplots(2,3,figsize=(12.8,7.9))
for j,m in enumerate(methods):
    rr=runs(m)
    b=rr.get('ref_'+m) or rr.get('n2_2x2')
    for i,shapes in enumerate([[(2,2),(4,4),(8,8)],[(4,1),(16,1),(64,1)]]):
        ax=axes[i,j]
        frame(ax,m+'   /   '+'   '.join('%d×%d'%v for v in shapes))
        if not b:
            ax.text(.5,.5,'Awaiting reference',transform=ax.transAxes,ha='center');continue
        anchor=int(b['cores'])
        xx=[1,2,4,8,16,32,64] if anchor==1 else [4,8,16,32,64]
        ticks(ax,'x',xx);ticks(ax,'y',[v//anchor for v in xx])
        ax.set_xlim(anchor*.84,76);ax.set_ylim(.55,88/anchor)
        ax.plot([anchor,64],[1,64/anchor],':',color='#8294a7',lw=2)
        for n in colors:
            points=[]
            if n==1 and anchor==1:points.append((1,1.))
            for x,z in shapes:
                r=rr.get('n%d_%dx%d'%(n,x,z))
                if r:points.append((x*z,float(b['T10'])/float(r['T10'])))
            if points:
                ax.plot(*zip(*points),color=colors[n],marker=symbols[n],mfc='white',mew=1.4,ms=6)
        ax.set_ylabel('Speedup   /   '+('1 rank' if anchor==1 else '4 ranks, 2 nodes, 2×2'))
        if i:ax.set_xlabel('Active physical cores')
fig.tight_layout(rect=(0,.065,1,1),h_pad=2.7,w_pad=1.5)
fig.legend(handles=[Line2D([],[],color=colors[n],marker=symbols[n],mfc='white',label='%d node%s'%(n,'s' if n>1 else '')) for n in colors]+
           [Line2D([],[],ls=':',color='#8294a7',lw=2,label='Ideal')],ncol=5,loc='lower center',frameon=False)
save(fig,'scaling')
fig,axes=plt.subplots(2,3,figsize=(12.8,7.3))
for j,m in enumerate(methods):
    rr=runs(m)
    for i,(field,unit) in enumerate([('T10','Steps 11–20 (s)'),('BW_rank','Triad GB/s per rank')]):
        ax=axes[i,j];frame(ax,m+'   /   16×4, 64 ranks')
        ticks(ax,'x',[1,2,4,8]);ax.set_xlim(.8,10)
        ax.set_ylabel(unit);ax.set_ylim(bottom=0)
        if i:ax.set_xlabel('Nodes')
        pairs=[(n,rr['n%d_16x4'%n]) for n in colors if 'n%d_16x4'%n in rr]
        ax.plot([n for n,r in pairs],[float(r[field]) for n,r in pairs],color='#0073b5')
        for n,r in pairs+([(2,rr['sock2_16x4'])] if 'sock2_16x4' in rr else []):
            y=float(r[field]);compact=r['mapping']=='compact'
            err=[[y-float(r['minT10'])],[float(r['maxT10'])-y]] if not i else None
            ax.errorbar(n,y,yerr=err,fmt='s' if compact else 'o',capsize=4,mfc='white',mew=1.6,
                        color='#d45100' if compact else '#0073b5')
            if not i:
                ax.annotate('n='+r['count'],(n,y),xytext=(0,-17 if compact else 9),textcoords='offset points',fontsize=8,ha='center')
        ax.relim();ax.autoscale(enable=True,axis='y');ax.set_ylim(0,max(1,ax.get_ylim()[1]*1.18))
fig.tight_layout(rect=(0,.07,1,1),w_pad=1.3,h_pad=2.2)
fig.legend(handles=[Line2D([],[],color='#0073b5',marker='o',mfc='white',label='Both sockets'),
    Line2D([],[],ls='',color='#d45100',marker='s',mfc='white',label='One socket per node (2 nodes)')],
    loc='lower center',ncol=2,frameon=False)
save(fig,'bandwidth')
