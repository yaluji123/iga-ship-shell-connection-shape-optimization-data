"""Stress-only comparison for the groin vault. The complete Figure 9 is in article_figures."""
from pathlib import Path
import argparse
import csv
import json
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt, font_manager
from matplotlib.patches import Polygon, Rectangle, Circle
from matplotlib.lines import Line2D

font_manager.findfont("Times New Roman",fallback_to_default=False)
plt.rcParams.update({
    'font.family':'Times New Roman','mathtext.fontset':'custom','mathtext.rm':'Times New Roman',
    'mathtext.it':'Times New Roman:italic','mathtext.bf':'Times New Roman:bold',
    'mathtext.cal':'Times New Roman:italic','mathtext.fallback':None,'font.size':10.7,
    'axes.labelsize':10.7,'xtick.labelsize':10.0,'ytick.labelsize':10.0,
    'pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':.75,
    'xtick.major.size':3,'ytick.major.size':3,'xtick.major.pad':3,'ytick.major.pad':3,
    'axes.labelpad':2,'axes.axisbelow':True,'savefig.facecolor':'white',
    'legend.frameon':False,'legend.handletextpad':.42,'legend.handlelength':1.75,
    'legend.fontsize':9.7,'legend.columnspacing':.78,'legend.labelspacing':.16,
    'legend.borderpad':.15,'legend.borderaxespad':.3
})
NAVY='#173F61'; BLUE='#215C99'; GREEN='#007565'; RED='#B3442B'; GRAY='#475C70'
GRID='#DAE2E9'
WIDTH,HEIGHT=3.40,2.55

def read(p):
    return json.loads(Path(p).read_text(encoding='utf-8-sig'))

def write(p, rows):
    with p.open('w', encoding='utf8', newline='') as f:
        csv.writer(f,lineterminator='\n').writerows(rows)

def axes(fig, slot, rect=(.177,.202,.795,.746)):
    nrows,index=slot
    x,y,w,h=rect
    ncols=1 if nrows==1 else 2
    row,col=divmod(index,ncols)
    return fig.add_axes([(col+x)/ncols, (nrows-1-row+y)/nrows, w/ncols, h/nrows])

def export(draw,out,number,nrows):
    out.mkdir(exist_ok=True,parents=True)
    stem='Groin_stress_comparison'
    for j in range(2*nrows):
        fig=plt.figure(figsize=(WIDTH,HEIGHT))
        draw(fig,(1,0),j)
        for ext in ('pdf','png'):
            fig.savefig(out/(stem+'%s_panel.'%('abcdef'[j])+ext),dpi=600)
        plt.close(fig)
    fig=plt.figure(figsize=(WIDTH*2,HEIGHT*nrows))
    for j in range(2*nrows):
        draw(fig,(nrows,j),j)
        fig.text((j%2+.010)/2,(nrows-j//2-.017)/nrows,'('+'abcdef'[j]+')',
                  va='top',ha='left',fontsize=10.8,weight='bold')
    fig.savefig(out/(stem+'.pdf'))
    fig.savefig(out/(stem+'.png'),dpi=600)
    fig.savefig(out/'preview.png',dpi=165)
    plt.close(fig)

def clean_plot(a):
    a.grid(color=GRID,lw=.45)
    a.tick_params(direction='out')


parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--results',type=Path,default=Path(__file__).resolve().parent/'results')
parser.add_argument('--out',type=Path,default=Path('figure'))
args=parser.parse_args()
r=args.results
out=args.out
out.mkdir(parents=True,exist_ok=True)
def elevation(X,ab):
    """Elevation at prescribed plan abscissae via bisection of a cubic."""
    a,b=ab[:2]
    low=np.zeros_like(X,dtype=float); high=np.ones_like(low)
    for _ in range(54):
        t=.5*(low+high); u=1.-t
        x=62.5*u**3 + 3*312.5*t*u*u + 3000*(1-b)*t*t*u+1000*t**3
        low=np.where(x<X,t,low);high=np.where(x<X,high,t)
    assert abs(x-X).max()<1e-9
    return 600*a*t*u*u + 600*t*t*u+200*t**3


search=read(r.parent/'common_search'/'search_6x4.json')
assert search['success']
params={'published':search['reference']['x'],'optimized':search['final']['x']}
xx=np.linspace(62.5,1000.,1001)
station=(xx-62.5)*np.sqrt(2)
z0=elevation(xx,params['published'])
z1=elevation(xx,params['optimized'])
dz=z1-z0
write(out/'groin_shape.csv',[['Plan distance (mm)','Reference height (mm)','Optimized height (mm)','Change (mm)']]+list(zip(station,z0,z1,dz)))
print(dz.min(),dz.max(),station[dz.argmin()],station[dz.argmax()])
def proj(x,y,z):
    return np.array([.8660254037844386*x-.5*y,.25*x+.4330127018922193*y+.8660254037844386*z])

def view(a):
    a.set(xlim=(-1540,1540),ylim=(-1000,1075))
    a.set_axis_off()
    q=np.linspace(62.5,1000.,160); z=elevation(q,params['published'])
    def patch(side,x,v):
        y=-1000+v*x
        X=1000-x
        X,Y=[(X,y),(-y,X),(-X,-y),(y,-X)][side]
        return proj(X,Y,elevation(x,params['published']))
    def line(side,x,v):
        y=-1000+v*x
        X=x-1000
        X,Y=[(X,y),(-y,X),(-X,-y),(y,-X)][side]
        return proj(X,Y,elevation(x,params['published']))
    for side,col in enumerate(['#B9CFE2','#DCEAEF','#B9CFE2','#DCEAEF']):
        u=patch(side,q,0.)
        v=patch(side,q[::-1],1.)
        w=line(side,q,1.)
        l=line(side,q[::-1],0.)
        perimeter=np.hstack([u,l,w,v])
        a.fill(*perimeter,fc=col,ec='#567B8D',lw=.52,zorder=1)
        for t in np.linspace(0,1,11):
            a.plot(*patch(side,q,t),color='#7592A5',lw=.35,zorder=2)
            a.plot(*line(side,q,t),color='#7592A5',lw=.35,zorder=2)
        a.plot(*patch(side,q,1.),c=NAVY,lw=1.4,zorder=3)
    p=np.array([[-1,-1],[1,-1],[1,1],[-1,1],[-1,-1]])*1000
    a.plot(*proj(*p.T,np.zeros(5)),color=GRAY,lw=.85,ls='--',zorder=0)
    for x,y in p[:-1]:
        a.scatter(*proj(x,y,0),marker='s',s=18,color=NAVY,zorder=4)
    def tag(xy,t,l):
        a.annotate(l,xy=xy,xytext=t,color=NAVY,ha='center',va='center',
          arrowprops=dict(arrowstyle='-',lw=.68,shrinkA=1,shrinkB=1,color=NAVY))
    tag(patch(2,np.array([420]),1.).ravel(),(-664,863),'Shared groin')
    tag(proj(-1000,-1000,0),(-827,-864),'Corner bearing')
    tag(proj(0,-1000,0),(534,-801),'Tie')
    tag(patch(1,np.array([550]),.65).ravel(),(780,859),'Shell panel')

def draw(fig,slot,i):
    if i==0:
        view(axes(fig,slot,(0.,0.,1.,.985)))
    elif i==1:
        a=axes(fig,slot,(.20,.186,.675,.765))
        a.set(xlim=(-.07,2.07),ylim=(-.07,2.07),aspect='equal',xlabel='Plan $x$ (m)',ylabel='Plan $y$ (m)')
        for xp,col in [(0,'#F1C691'),(1,'#E3EAF0')]:
            a.add_patch(Rectangle((xp,0),1,2,facecolor=col,edgecolor='none'))
        a.add_patch(Rectangle((0,0),2,2,fill=False,ec=NAVY,lw=.85))
        a.plot([0,2],[0,2],color=NAVY,lw=.8)
        a.plot([0,2],[2,0],color=NAVY,lw=.8)
        a.plot([0,2],[1,1],color=GRAY,lw=.6,ls='--')
        a.plot([1,1],[0,2],color=GRAY,lw=.6,ls='--')
        for xp in [0,2-.0625]:
            for yp in [0,2-.0625]:
                a.add_patch(Rectangle((xp,yp),.0625,.0625,fc=NAVY,ec=NAVY,lw=.4))
        for x,lab,col in [(.5,'10.31\nkN/m²','#F1C691'),(1.5,'3.75\nkN/m²','#E3EAF0')]:
            a.text(x,1.0,lab,va='center',ha='center',fontsize=10.5,bbox=dict(fc=col,ec='none',pad=.5))
        a.set_xticks([0,1,2]);a.set_yticks([0,1,2])
        a.spines[['top','right']].set_visible(False)

    elif i==2:
        a=axes(fig,slot,(.181,.213,.779,.719))
        clean_plot(a)
        a.plot(station,z0,c=GRAY,lw=1.25,ls='--',label='Reference',zorder=3)
        a.plot(station,z1,c=BLUE,lw=1.45,label='Optimized',zorder=2)
        a.set(xlim=(0,1350),ylim=(0,212),xlabel='Plan distance along groin (mm)',ylabel='Elevation (mm)')
        a.set_xticks([0,300,600,900,1200]);a.set_yticks([0,50,100,150,200])
        a.legend(loc='lower right')
    else:
        a=axes(fig,slot,(.181,.213,.779,.719))
        clean_plot(a)
        a.axhline(0,c=GRAY,lw=.8)
        a.fill_between(station,0,dz,where=dz>0,color='#E3F1EC',interpolate=True)
        a.fill_between(station,0,dz,where=dz<0,color='#F8E9E3',interpolate=True)
        a.plot(station,dz,c=NAVY,lw=1.3)
        for j,col in [(dz.argmax(),GREEN),(dz.argmin(),RED)]:
            a.plot(station[j],dz[j],marker='o',ms=4,c=col)
            a.annotate(('%+.2f'%dz[j]).replace('-','−'),(station[j],dz[j]),xytext=(8,1) if dz[j]>0 else (-12,11),textcoords='offset points',color=col,ha='left',va='center',fontsize=10.4)
        a.set(xlim=(0,1350),xlabel='Plan distance along groin (mm)',ylabel='Elevation change (mm)')
        a.set_xticks([0,300,600,900,1200])
        a.margins(y=.16)
export(draw,out,7,2)

