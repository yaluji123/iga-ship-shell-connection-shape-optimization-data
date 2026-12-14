"""Diagnostic comparison. Four fixed-prestrain groin searches, evaluated against the published profile."""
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
    stem='Figure_%02d'%number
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
labels={'published':'Published','mean_4x3':'Mean 4 × 3','4x3':'Segment 4 × 3',
        'mean_6x4':'Mean 6 × 4','6x4':'Segment 6 × 4'}
names=list(labels)
styles={'mean_4x3':(RED,'o','white'),'4x3':(RED,'v',RED),
        'mean_6x4':(BLUE,'s','white'),'6x4':(BLUE,'D',BLUE)}
checks={k:read(r/('checks_segment_'+k+'.json'))['designs'] for k in ('4x3','6x4','8x6')}
ordered_meshes=['16','24','32']
counts=[3072,6912,12288]
shapes={k:read(r/('search_'+k+'.json')) for k in names[1:]}
for k,s in shapes.items():
    assert s['success'] and s['minimum_slack']>=-s['configuration']['tolerance']
    assert s['rule']==('mean' if k.startswith('mean') else 'segment')
    assert np.allclose(s['reference']['x'],[.385,.326,.56],rtol=0,atol=1e-12)
params={'published':np.array([.385,.326,.56])}
params.update({k:np.array(s['final']['x']) for k,s in shapes.items()})
files={k:read(r/('fe_'+('reference' if k=='published' else k)+'.json')) for k in names}
fe={}
for k,f in files.items():
    assert np.allclose(f['a_b'],params[k][:2],rtol=0,atol=1.e-11)
    assert abs(params[k][2]-.56)<1.e-12
    fe[k]=[f['mesh_results'][g]['0.56'] for g in ordered_meshes]
    for mesh,data in checks.items():
        assert np.allclose(data[k]['x'],params[k],rtol=0,atol=1.e-11)
        assert abs(max(data[k]['stress_by_case'])-data[k]['vm_MPa'])<1e-7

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

xx=np.linspace(62.5,1000,301)
station=(xx-62.5)*np.sqrt(2)
profiles={k:elevation(xx,params[k]) for k in names}
relative={k:profiles[k]-profiles['published'] for k in names}
write(out/'groin_profiles.csv',[['Plan station (mm)']+[labels[k]+' elevation (mm)' for k in names]]+
      list(zip(station,*[profiles[k] for k in names])))
locations=[]; pts=[[],[],[]]
drops={}
regional={}
for k in names:
    p_iga=[c[k]['vm_MPa'] for c in checks.values()]
    p_fe=[]
    means=[]
    for i,item in enumerate(fe[k]):
        peak=item['max_von_mises']
        p=np.asarray(peak['coordinate_mm'])
        pos=np.minimum(p[:2],2000-p[:2])
        pts[i].append(pos)
        locations.append([labels[k],counts[i],peak['value_MPa'],*p,*pos])
        p_fe.append(peak['value_MPa'])
        means.append([item['regional_vm'][radius]['value_MPa'] for radius in ['100','200']])
    if k=='published':
        base=np.array(p_iga+p_fe)
        base_R=np.array(means)
    drops[k]=100*(1-np.asarray(p_iga+p_fe)/base)
    regional[k]=100*(1-np.asarray(means)/base_R)

write(out/'groin_peak_positions.csv',[['Profile','FE elements','Peak stress (MPa)','Global x (mm)','Global y (mm)',
      'Global z (mm)','Reflected x (mm)','Reflected y (mm)']]+locations)
write(out/'groin_peak_changes.csv',[['Profile','Evaluation','Peak stress reduction (%)']]+[
    [labels[k],mesh,val] for k in names[1:] for mesh,val in
    zip(['Segment '+g for g in checks]+['FE '+str(n) for n in counts],drops[k])])
write(out/'groin_regional_changes.csv',[['Profile','FE elements','Mean stress reduction at 100 mm (%)',
       'Mean stress reduction at 200 mm (%)']]+[[labels[k],n,*a] for k in names[1:] for n,a in zip(counts,regional[k])])
stats={'ab_and_prestrain_mm_per_m':{k:v.tolist() for k,v in params.items()},
       'max_elevation_change_mm':{k:float(abs(v).max()) for k,v in relative.items()},
       'max_rule_effect_mm':{k:float(abs(profiles[k]-profiles['mean_'+k]).max()) for k in ('4x3','6x4')},
       'max_mesh_effect_mm':{s:float(abs(profiles[k+'4x3']-profiles[k+'6x4']).max())
         for s,k in [('segment',''),('mean','mean_')]},
       'distance_to_inner_bearing_corner_mm':{str(n):[float(np.linalg.norm(p-62.5)) for p in q] for n,q in zip(counts,pts)}}
(out/'groin_figure_check.json').write_text(json.dumps(stats,indent=2),encoding='utf8')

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
        a=axes(fig,slot,(.165,.209,.807,.746))
        clean_plot(a)
        a.axhline(0,c=GRAY,lw=.85,ls=':')
        for key in names[1:]:
            co,m,fc=styles[key]
            mean=key.startswith('mean')
            a.plot(station,relative[key],c=co,lw=1.25,ls='--' if mean else '-',
                   marker=m,ms=4,mfc=fc,mec=co,mew=.92,markevery=(10 if mean else 26,32),label=labels[key])
        a.set(xlim=(0,1350),ylim=(-5.5,7.4),xlabel='Plan distance along groin (mm)',ylabel='Elevation change (mm)')
        a.set_xticks([0,400,800,1200]);a.set_yticks([-4,-2,0,2,4,6])
        a.legend(loc='upper center',ncol=2,handlelength=1.55,fontsize=9.5)
    elif i==3:
        a=axes(fig,slot,(.18,.203,.79,.745))
        a.set(xlim=(60,69),ylim=(60,69),xlabel='Local $x$ (mm)',ylabel='Local $y$ (mm)')
        a.set_aspect('equal',adjustable='box')
        a.set_xticks([60,62.5,65,67.5]);a.set_yticks([60,62.5,65,67.5])
        a.set_xticklabels(['60','62.5','65','67.5']);a.set_yticklabels(['60','62.5','65','67.5'])
        a.add_patch(Rectangle((60,60),2.5,2.5,fc='#E4E9ED',ec=GRAY,lw=.6,hatch='//'))
        a.text(61.25,61.3,'Bearing',color=NAVY,va='center',ha='center',fontsize=9.4,
               bbox={'fc':'#E4E9ED','ec':'none','pad':.65})
        a.axvline(62.5,ymax=.66,ls=':',lw=.7,color=GRAY)
        a.axhline(62.5,ls=':',lw=.7,color=GRAY)
        for n,group,col,m in zip(counts,pts,[RED,BLUE,GREEN],['o','s','^']):
            q=np.unique(np.asarray(group).round(7),axis=0)
            assert q.min()>60 and q.max()<69
            a.scatter(*q.T,marker=m,s=24,c=col,label=f'{n:,}')
        a.legend(loc='upper left',title='FE elements',title_fontsize=9.5,fontsize=9.4,
                 labelspacing=.12,handlelength=1.,handletextpad=.25)
    elif i==4:
        a=axes(fig,slot,(.172,.196,.801,.754))
        a.axhline(0,c=GRAY,lw=.8)
        a.grid(axis='y',lw=.48,color=GRID)
        a.axvline(2.55,lw=.75,color=GRAY,ls=':')
        x=np.r_[0.,1.,2.,3.1,4.1,5.1]
        for key in names[1:]:
            co,m,fc=styles[key]
            mean=key.startswith('mean')
            shift=-.085 if mean else .085
            for start in [0,3]:
                sl=slice(start,start+3)
                a.plot(x[sl]+shift,drops[key][sl],c=co,lw=1.02,ls='--' if mean else '-',
                     marker=m,ms=4.15,mfc=fc,mec=co,mew=.92,label=labels[key] if start==0 else None)
        a.set(xlim=(-.43,5.55),ylim=(-.8,29.5),ylabel='Peak stress reduction (%)')
        a.set_yticks([0,5,10,15,20,25]);a.set_xticks(x,['4×3','6×4','8×6','3,072','6,912','12,288'],fontsize=8.7)
        for x0,txt in [(.242,'IGA spans'),(.767,'FE elements')]:
            a.text(x0,-.165,txt,transform=a.transAxes,ha='center',va='top',fontsize=10.6)
        a.legend(loc='upper center',ncol=2,fontsize=9.4,handlelength=1.45)
    else:
        a=axes(fig,slot,(.17,.196,.805,.754))
        x=np.arange(3)
        a.grid(axis='y',color=GRID,lw=.5)
        a.axhline(0,c=GRAY,lw=.8)
        for name in ['4x3','6x4']:
            for n,radius in enumerate([100,200]):
                co,m,_=styles[name]
                a.plot(x,regional[name][:,n],color=co,marker=m,mfc=co if n==0 else 'white',
                      ls='-' if not n else '--',ms=5,lw=1.25,label=name.replace('x','×')+', '+str(radius)+' mm')
        a.set(xlim=(-.14,2.14),ylim=(-4.4,8.6),xlabel='FE elements',ylabel='Mean stress reduction (%)')
        a.set_xticks(x,[f'{n:,}' for n in counts]);a.set_yticks([-4,-2,0,2,4,6,8])
        a.legend(loc='upper center',ncol=2,fontsize=9.3,handlelength=1.35)
export(draw,out,7,3)
