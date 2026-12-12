"""Render the parabolic-cylinder error ratios from the archived shell responses."""
import argparse
from pathlib import Path
import csv
import math
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager as fm
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator, FuncFormatter

PANEL_TITLES = [
    '(a) Compatible Q3, bending', '(b) Dual projection, bending',
    '(c) Compatible Q3, bending and twist', '(d) Dual projection, bending and twist',
    '(e) Compatible Q3, membrane shear', '(f) Dual projection, membrane shear']
COLORS = {10:'#3B6084',1:'#AF5923',.1:'#177259'}
SYMBOLS = {2:'o',4:'^',8:'s',16:'D'}
A,B = 2.72,1.52
FIELD=['generator','bending_twist','membrane_shear']
ARMS=['compatible','full_dual']

def setup():
    fm.findfont("Times New Roman",fallback_to_default=False)
    mpl.rcParams.update({
        'font.family':'Times New Roman','font.size':9.0,'axes.linewidth':.67,
        'axes.labelsize':9.1,'xtick.labelsize':8.45,'ytick.labelsize':8.45,
        'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','axes.unicode_minus':True,
        'mathtext.fontset':'custom','mathtext.rm':'Times New Roman',
        'mathtext.it':'Times New Roman:italic','mathtext.bf':'Times New Roman:bold',
        'mathtext.cal':'Times New Roman:italic','mathtext.fallback':None
    })

def read_table(path):
    with path.open('r',encoding='utf-8-sig',newline='') as fp:
        entries=list(csv.DictReader(fp))
    def index(arm):
        records={}
        for r in entries:
            if r['arm']!=arm:continue
            key=(r['field'],float(r['t_mm']),int(r['Nu']),int(r['Nv']))
            assert key not in records
            records[key]=(float(r['u_L2_relative']),float(r['signed_two_face_tensor_stress_L2_relative']))
        assert len(records)==56
        return records
    present=index('native')
    data=[]
    for arm in ARMS:
        arm_rows=index(arm)
        assert set(arm_rows)==set(present)
        for key,(eu,es) in arm_rows.items():
            pu,ps=present[key]
            assert min(pu,ps,eu,es)>0
            data.append((*key,arm,eu,pu,es,ps,eu/pu,es/ps))
    return data

def save(fig,out,name):
    fig.savefig(out/(name+'.pdf'),dpi=600,metadata={'Title':name,'Creator':'Matplotlib'})
    fig.savefig(out/(name+'.png'),dpi=600)
    plt.close(fig)

def panel(fig,origin,data,j):
    i,k=divmod(j,2)
    sub=[row for row in data if row[0]==FIELD[i] and row[4]==ARMS[k]]
    assert len(sub)==(24 if i!=2 else 8)
    x0,y0=origin
    w,h=fig.get_size_inches()
    ax=fig.add_axes(((x0+.637)/w,(y0+.397)/h,(A-.715)/w,(B-.49)/h))
    if i<2:
        ax.set(xscale='log',yscale='log')
        if k==0:
            limits=(.61,22000.),(.54,340.)
            ticks=[1,10,100,1000,10000],[1,10,100]
        else:
            limits=(.0055,1.72),(.003,1.8)
            ticks=[.01,.1,1],[.01,.1,1]
    elif k==0:
        limits=(.265,1.095),(.85,1.395)
        ticks=[.3,.5,.7,.9,1],[.9,1,1.1,1.2,1.3]
    else:
        limits=(.68,4.59),(.994,1.04)
        ticks=[1,2,3,4],[1,1.01,1.02,1.03,1.04]
    ax.set_xlim(*limits[0]); ax.set_ylim(*limits[1])
    for axis,values in zip([ax.xaxis,ax.yaxis],ticks):
        axis.set_major_locator(FixedLocator(values))
        axis.set_minor_locator(NullLocator())
        axis.set_major_formatter(FuncFormatter(lambda v,_:f"{v:g}"))
    ax.tick_params(which='major',length=2.6,pad=2,width=.65)
    ax.set_xlabel('Displacement error ratio',labelpad=1.4)
    ax.set_ylabel('Stress tensor error ratio',labelpad=2.2,y=.434)
    ax.spines[['top','right']].set_visible(False)
    for line in (ax.axvline,ax.axhline):
        line(1,c='#70767B',ls=(0,(3,2)),lw=.72,zorder=-1)
    for ny in [4,2]:
        for _,t,ns,nv,_,_,_,_,_,x,y in sub:
            if nv!=ny:continue
            assert limits[0][0]<x<limits[0][1] and limits[1][0]<y<limits[1][1]
            color=COLORS[t]
            # The larger hollow marks keep coincident Ny=2 and Ny=4 samples visible.
            size=(5.90 if ny==4 else 3.85)*({'D':.88,'^':1.1}.get(SYMBOLS[ns],1))
            ax.plot([x],[y],marker=SYMBOLS[ns],markersize=size,lw=0,
                markerfacecolor='none' if ny==4 else color,
                markeredgecolor=color,markeredgewidth=.82 if ny==4 else .20,
                zorder=2 if ny==4 else 3)
    return ax
def key(fig,y0=0):
    w,h=fig.get_size_inches()
    ax=fig.add_axes([0,y0/h,1,.50/h]);ax.set_xlim(-w/2,w/2);ax.set_ylim(0,.50)
    ax.set_axis_off()
    entries=[(-1.98,'o',COLORS[10],'$t$ = 10 mm'),(-1.04,'o',COLORS[1],'$t$ = 1 mm'),
          (-.17,'o',COLORS[.1],'$t$ = 0.1 mm'),(.83,'o','#31373B','$N_y$ = 2'),(1.55,'o','#31373B','$N_y$ = 4')]
    for i,(x,s,col,txt) in enumerate(entries):
        ax.plot([x],[.355],marker=s,mfc='none' if i==4 else col,mec=col,mew=.9 if i==4 else .55,ms=5.9 if i==4 else 4.35)
        ax.text(x+.103,.355,txt,va='center',ha='left',fontsize=9.0)
    for x,(n,s) in zip([-1.36,-.62,.11,.84],SYMBOLS.items()):
        ax.plot([x],[.139],marker=s,color='#31373B',ms=4.35,mew=.55)
        ax.text(x+.103,.139,f'$N_s$ = {n}',va='center',ha='left',fontsize=9.0)
def render(source,out):
    out.mkdir(parents=True,exist_ok=True)
    setup()
    data=read_table(source)
    with (out/'shell_error_ratios.csv').open('w',encoding='utf8',newline='') as fp:
        cw=csv.writer(fp);cw.writerow(['field','t_mm','Ns','Ny','comparison','e_u_comp','e_u_present','e_sigma_comp','e_sigma_present','displacement_ratio','stress_ratio'])
        cw.writerows(data)
    for i,letter in enumerate('abcdef'):
        fig=plt.figure(figsize=(A,B))
        panel(fig,(0,0),data,i)
        save(fig,out,'Figure_02'+letter+'_panel')
    fig=plt.figure(figsize=(4.58,.5));key(fig);save(fig,out,'Figure_02_key')
    spacing=.13
    pitch=B+.31
    fig=plt.figure(figsize=(2*A+spacing,3*pitch+.53))
    w,h=fig.get_size_inches()
    for j,ttl in enumerate(PANEL_TITLES):
        i,k=divmod(j,2)
        left,bottom=k*(A+spacing),.53+(2-i)*pitch
        panel(fig,(left,bottom+.31),data,j)
        fig.text((left+A/2)/w,(bottom+.156)/h,ttl,va='center',ha='center',fontsize=9.6)
    key(fig)
    save(fig,out,'Figure_02')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('source',type=Path,nargs='?',default=Path(__file__).with_name('manufactured_shells.csv'))
    ap.add_argument('output',type=Path,nargs='?',default=Path('.'))
    a=ap.parse_args()
    render(a.source,a.output)
