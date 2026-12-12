"""Figure 5. Shell connection with a fixed attachment and alternative geometric extensions."""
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

def axes(fig, slot, rect=(.174,.202,.773,.746)):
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


from scipy.interpolate import BSpline

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parent)
parser.add_argument('--out',type=Path,default=Path('figure'))
args=parser.parse_args(); root=args.root; out=args.out
out.mkdir(parents=True,exist_ok=True)
q=np.linspace(0.,1.,601)
v=q.copy()
z0=np.zeros(2)
betas=[]
rows=[]
series=[]
for prefix,label in [('','Minimum norm'),('quadratic_','Quadratic')]:
    key=prefix+'opt_C_1'
    run=read(root/(key+'.json'))
    assert run['success']
    b=np.array(run['final']['beta_mm'])
    betas.append(b)
    iga=read(root/(prefix+'cross_iga.json'))
    ci=[]; cf=[]
    for i,n in enumerate([40,80,120]):
        fe=read(root/(prefix+'fe_'+str(n)+'.json'))
        for method,record,name,values in [('IGA',iga[str(i)],'C_Nmm',ci),
                                          ('FE',fe,'compliance_Nmm',cf)]:
            if 'beta_mm' in record[key]:
                assert np.allclose(record[key]['beta_mm'],b,atol=1e-8,rtol=0)
            start,end=record['reference'][name],record[key][name]
            drop=100*(1-end/start)
            rows.append([label,method,i+1,*b,start,end,drop])
            values.append(drop)
    series.append((ci,cf))
write(out/'pair_compliance.csv', [['Extension','Analysis','Level','p1_mm','p2_mm',
      'Reference_Nmm','Level_2_profile_Nmm','Reduction_pct']]+rows)

def dz(x,b):
    return 3*x*(1-x)*((1-x)*b[0]+x*b[1])

def yb(v,form):
    if form=='cubic':return (1-v)**3-1.6*v*(1-v)**2-.8*v*v*(1-v)
    if form=='quadratic':return (1-v)*(1-3*v)
    if form=='free':return (1-v)**3
    if form=='refit':
        return BSpline([0,0,0,0,.5,1,1,1,1],[1,-14/300,-10/300,-2/300,0],3)(v)
    raise ValueError(form)

def xyz(shell,q,v,b,form='cubic'):
    q,v=np.broadcast_arrays(q,v)
    z=96*q*(1-q)
    if shell=='A':return np.column_stack((600*q,-220*v,z+8*v*(1-v)+(1-v)**3*dz(q,b)))
    return np.column_stack((600*q,160*v,z+240*v+12*v*(1-v)+yb(v,form)*dz(q,b)))

def project(pts):
    x,y,z=pts.T
    return np.c_[x+.66*y,z+.31*y+.12*x]

for form in ['cubic','quadratic','refit']:
    assert np.allclose(yb(np.array([0,1/3,1]),form),[1,0,0],rtol=0,atol=1e-14)
zmin=dz(.5,betas[0])
extension=[zmin*yb(v,form) for form in ['cubic','quadratic','refit','free']]
write(out/'pair_extension.csv',[['v','Minimum_norm_mm','Quadratic_mm','Refitted_mm','Interior_constraint_omitted_mm']]+
      list(zip(v,*extension)))
write(out/'pair_profiles.csv',[['q','Initial_mm','Minimum_norm_mm','Quadratic_mm']]+
      list(zip(q,*(96*q*(1-q)+dz(q,b) for b in [z0,*betas]))))
sec=[]
for b,form in [(z0,'cubic'),(betas[0],'cubic'),(betas[1],'quadratic')]:
    sec.append(np.vstack([xyz('A',.5,v[::-1],b),xyz('B',.5,v,b,form)[1:]]))
write(out/'pair_section.csv',[['y_mm','Initial_mm','Minimum_norm_mm','Quadratic_mm']]+
      list(zip(sec[0][:,1],*(p[:,2] for p in sec))))

def draw(fig,slot,i):
    if i==0:
        a=axes(fig,slot,(0,.0,.998,.98));a.set_axis_off()
        a.set(xlim=(-198,794),ylim=(-210,475))
        b=betas[0]
        for shell,col,counts in [('B','#DCEFE8',(8,8)),('A','#DCEAF4',(6,5))]:
            M=np.vstack([project(xyz(shell,q,0.,b)),project(xyz(shell,q[::-1],1.,b))])
            a.add_patch(Polygon(M,closed=True,facecolor=col,edgecolor='none'))
            for u in np.linspace(0,1,counts[0]+1):
                a.plot(*project(xyz(shell,u,v,b)).T,lw=.45,color='#7592a5')
            for vs in np.linspace(0,1,counts[1]+1):
                a.plot(*project(xyz(shell,q,vs,b)).T,lw=.45,color='#7592a5')
        for vs in [1/3,1.]:
            a.plot(*project(xyz('B',q,vs,b)).T,lw=1.75,color=GREEN)
        a.plot(*project(xyz('B',q,0.,b)).T,lw=1.95,color=RED)
        for xx in np.linspace(0.,1.,8):
            x,y=project(xyz('A',xx,1.,b))[0]
            a.annotate('',xy=(x,y-58-43*xx),xytext=(x,y),
                       arrowprops=dict(arrowstyle='-|>',mutation_scale=8,lw=.85,color=NAVY))
        a.text(225,-188,'Vertical line load',color=NAVY,ha='center')
        def pointer(label,p,xy,col):
            a.annotate(label,xy=project(p)[0],xytext=xy,color=col,ha='center',va='center',
                arrowprops=dict(arrowstyle='-',lw=.7,shrinkA=1.6,shrinkB=.0,color=col))
        pointer('Shell B',xyz('B',.16,.66,b),(17,429),NAVY)
        pointer('Restrained edge',xyz('B',.47,1,b),(427,429),GREEN)
        pointer('Fixed line',xyz('B',.04,1/3,b),(-62,212),GREEN)
        pointer('Joint',xyz('B',.96,0.,b),(709,1),RED)
        pointer('Shell A',xyz('A',.77,.59,b),(667,-111),NAVY)
    elif i==1:
        a=axes(fig,slot)
        for pts,col,style,label in zip(sec,[GRAY,BLUE,RED],['--','-',(0,(3,1.8))],
                                       ['Initial','Minimum norm','Quadratic']):
            a.plot(pts[:,1],pts[:,2],color=col,ls=style,lw=1.55,label=label)
        pts=xyz('B',.5,np.array([1/3,1]),z0)
        a.scatter(*pts[:,1:].T,s=34,color=GREEN,marker='^',label='Restrained',zorder=5)
        a.annotate('Joint',xy=(0,43),xytext=(59,22),ha='center',va='center',color=NAVY,
                   arrowprops=dict(arrowstyle='-',lw=.7,shrinkB=1,color=NAVY))
        a.set(xlabel='Transverse coordinate, $y$ (mm)',ylabel='Elevation, $z$ (mm)',xlim=(-240,200),ylim=(0,300))
        a.set_xticks([-200,-100,0,100,200]);a.set_yticks([0,100,200,300])
        a.legend(loc='upper left',fontsize=9.7)
        clean_plot(a)
    elif i==2:
        a=axes(fig,slot)
        clean_plot(a)
        a.axvline(1/3,ymin=0,ymax=.85,lw=.85,ls='--',color=GREEN)
        for j,col,ls,label in [(3,GRAY,':','No interior constraint'),(2,'#875F98','-.','Refitted after insertion'),
                               (0,BLUE,'-','Minimum norm'),(1,RED,'--','Quadratic')]:
            a.plot(v,extension[j],lw=1.55,ls=ls,c=col,label=label)
        a.scatter([1/3],[0],s=29,c=GREEN,marker='^',zorder=5)
        a.text(.306,10.2,'Fixed line',color=GREEN,rotation=90,va='bottom',fontsize=9.3,ha='right')
        a.set(xlabel='Transverse parameter $v$',ylabel='Elevation change on B (mm)',
              xlim=(0,1),ylim=(-8.5,22))
        a.set_xticks([0,.25,.5,.75,1]);a.set_yticks([-5,0,5,10,15,20])
        h,l=a.get_legend_handles_labels()
        a.legend([h[j] for j in [2,3,1,0]],[l[j] for j in [2,3,1,0]],loc='upper right',fontsize=9.3)
    else:
        a=axes(fig,slot)
        clean_plot(a)
        x=np.arange(1,4)
        for pair,label,col,m in zip(series,['Minimum norm','Quadratic'],[BLUE,RED],['o','s']):
            for v0,method,ls,mc in [(pair[0],'IGA','-',col),(pair[1],'FE','--','white')]:
                a.plot(x,v0,c=col,lw=1.35,ls=ls,label=label+', '+method,marker=m,ms=4.9,mfc=mc,mew=1.0)
        a.set(xlim=(.82,3.18),ylim=(4.8,10.65),xlabel='Mesh level',ylabel='Compliance reduction (%)')
        a.set_xticks(x);a.set_yticks([5,6,7,8,9,10])
        a.legend(loc='upper right',fontsize=9.2,borderaxespad=.25,handlelength=1.5)

export(draw,out,5,2)
