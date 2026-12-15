"""Generate the panels for Figures 8–10 and the legend for Figure 11."""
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
WIDTH,HEIGHT=3.40,2.39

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


import sys
root=Path(sys.argv[1])
out=Path(sys.argv[2])
out.mkdir(exist_ok=True,parents=True)
r=root/'Groin_Vault_Replication_Data'/'results'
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
rec=read(r.parent/'energy_reference'/'envelope_4.json')
discrete=read(r.parent/'energy_reference'/'discrete.json')
assert rec['published']['x']==search['initial']['x']==[0.385,0.326,0.56]
zi=elevation(xx,rec['initial']['x'])
ze=elevation(xx,discrete['final']['x'])
de=ze-z0
assert np.isclose(abs(de).max(),discrete['delta_max_mm'])
rows=np.loadtxt(r.parent/'energy_reference'/'discrete_profile.csv',delimiter=',',skiprows=1)
assert np.allclose(rows,np.stack([xx,zi,z0,ze,de],axis=1),atol=1e-8,rtol=0)
write(out/'Figure_09_profiles.csv',[['Plan_distance_mm','Parabolic_fit_mm','Hawkins_mm','Energy_design_mm','Stress_design_mm','Energy_minus_Hawkins_mm','Stress_minus_Hawkins_mm']]+list(zip(station,zi,z0,ze,z1,de,dz)))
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
    for side,col in enumerate(['#9CBED8','#D6E9EA','#9CBED8','#D6E9EA']):
        u=patch(side,q,0.)
        v=patch(side,q[::-1],1.)
        w=line(side,q,1.)
        l=line(side,q[::-1],0.)
        perimeter=np.hstack([u,l,w,v])
        a.fill(*perimeter,fc=col,ec='#567B8D',lw=.52,zorder=1)
        for t in np.linspace(0,1,11):
            a.plot(*patch(side,q,t),color='#7592A5',lw=.35,zorder=2)
            a.plot(*line(side,q,t),color='#7592A5',lw=.35,zorder=2)
        a.plot(*patch(side,q,1.),c=RED,lw=1.7,zorder=3)
    p=np.array([[-1,-1],[1,-1],[1,1],[-1,1],[-1,-1]])*1000
    a.plot(*proj(*p.T,np.zeros(5)),color=GRAY,lw=.85,ls='--',zorder=0)
    for x,y in p[:-1]:
        a.scatter(*proj(x,y,0),marker='s',s=18,color=NAVY,zorder=4)
    def tag(xy,t,l):
        a.annotate(l,xy=xy,xytext=t,color=NAVY,ha='center',va='center',
          arrowprops=dict(arrowstyle='-',lw=.68,shrinkA=1,shrinkB=1,color=NAVY))
    tag(patch(2,np.array([420]),1.).ravel(),(-664,863),'Design edge')
    tag(proj(-1000,-1000,0),(-827,-864),'Corner bearing')
    tag(proj(0,-1000,0),(534,-801),'Tie')
    tag(patch(1,np.array([550]),.65).ravel(),(780,859),'Shell panel')

def final_groin(fig,slot,i):
    if i==2:
        a=axes(fig,slot,(.181,.213,.779,.719))
        clean_plot(a)
        a.plot(station,zi,c='#555D68',lw=1.2,ls='--',label='Parabolic fit')
        a.plot(station,z0,c=NAVY,lw=1.35,label='Hawkins et al.')
        a.plot(station,ze,c=GREEN,ls='none',marker='o',ms=4.0,mfc='white',mew=1.05,markevery=(36,77),label='Energy minimization',zorder=4)
        a.plot(station,z1,c=RED,lw=1.2,ls='-.',label='Stress minimization')
        a.set(xlim=(0,1350),ylim=(0,212),xlabel='Plan distance along groin (mm)',ylabel='Elevation (mm)')
        a.set_xticks([0,300,600,900,1200]);a.set_yticks([0,50,100,150,200])
        a.legend(loc='lower right',fontsize=9.4,labelspacing=.17)
    else:
        a=axes(fig,slot,(.181,.213,.779,.719))
        clean_plot(a)
        a.axhline(0,c=NAVY,lw=.65)
        a.plot(station,de,c=GREEN,lw=1.15,marker='o',ms=3.6,mfc='white',mew=.95,markevery=(36,77))
        a.plot(station,dz,c=RED,lw=1.4,ls='-.')
        for v,j,col,dx,dy in [(dz,dz.argmax(),RED,6,2),(dz,dz.argmin(),RED,-47,-4),(de,de.argmax(),GREEN,-11,13)]:
            a.plot(station[j],v[j],marker='o',ms=4,c=col)
            a.annotate(('%+.2f'%v[j]).replace('-','−'),(station[j],v[j]),xytext=(dx,dy),textcoords='offset points',color=col,ha='left',va='center',fontsize=10.5,arrowprops=dict(arrowstyle='-',color=col,lw=.6)if dx<0 else None)
        a.set(xlim=(0,1350),ylim=(-6.3,6.3),xlabel='Plan distance along groin (mm)',ylabel='Elevation difference (mm)')
        a.set_xticks([0,300,600,900,1200]);a.set_yticks([-6,-4,-2,0,2,4,6])
from matplotlib.patches import Arc, FancyArrowPatch
from scipy.interpolate import BSpline,PPoly
mpl.rcParams.update({'font.size':10.2,'mathtext.default':'it','text.color':'#182937','axes.labelcolor':'#182937'})
def board(f,w=100,h=70):
 a=f.add_axes([0,0,1,1]);a.set_xlim(0,w);a.set_ylim(0,h);a.axis('off');return a
def tx(a,x,y,s,col=NAVY,sz=10,**kw):
 return a.text(x,y,s,fontsize=sz,color=col,ha=kw.pop('ha','center'),va=kw.pop('va','center'),zorder=20,**kw)
def seg(a,p,q,col=NAVY,lw=.85,ls='-',**kw):
 return a.plot(*zip(p,q),color=col,lw=lw,ls=ls,**kw)
def ar(a,p,q,col=NAVY,lw=.88,sty='-|>',**kw):
 a.add_patch(FancyArrowPatch(p,q,color=col,lw=lw,arrowstyle=sty,mutation_scale=8,shrinkA=0,shrinkB=0,zorder=10,**kw))
def label(a,t,xy,at,col=NAVY,sz=9.8,ha='center'):
 a.annotate(t,xy,xytext=at,ha=ha,va='center',fontsize=sz,color=col,arrowprops=dict(arrowstyle='-',color=col,shrinkA=2,shrinkB=1,lw=.75),zorder=18)
def dim(a,p,q,s,col=GRAY,rot=0):
 ar(a,p,q,col,.7,'<->')
 tx(a,(p[0]+q[0])/2,(p[1]+q[1])/2,s,col,9.5,rotation=rot,bbox=dict(fc='white',ec='none',pad=1.4))
def panel(n,j,draw,H=2.39):
 f=plt.figure(figsize=(3.40,H));draw(f)
 for ext in ('pdf','png'):
  f.savefig(out/f'Figure_{n:02}{j}_panel.{ext}',dpi=600,facecolor='white')
 plt.close(f)
def plate(f):
 a=board(f,100,97)
 a.add_patch(Rectangle((16,26),58,58,fc='#E7EFF3',ec=NAVY,lw=.95))
 a.add_patch(Rectangle((45,55),29,29,fc='#B6D8E4',ec='none'))
 seg(a,(16,55),(74,55),GRAY,.7,'--');seg(a,(45,26),(45,84),GRAY,.7,'--')
 for k in range(5):
  x=20+12.5*k;y=30+12.5*k
  for start,end in [((x,84),(x,89)),((x,26),(x,21)),((16,y),(11,y)),((74,y),(79,y))]:ar(a,start,end,BLUE)
 tx(a,45,93,r'$\sigma_{yy}=1$');tx(a,89,55,r'$\sigma_{xx}=\alpha$')
 tx(a,59.5,70,'Modelled\nquadrant');tx(a,27,69,'Design\nboundary',RED)
 a.add_patch(Circle((45,55),4.143,fc='white',ec=RED,lw=1.7,zorder=5))
 seg(a,(34,65),(42,58),RED,.85);tx(a,70,58,'$x$');tx(a,48,81,'$y$')
 for x in [40.857,49.143]:seg(a,(x,55),(x,45),GRAY,.6)
 ar(a,(41,46),(49,46),GRAY,.6,'<->');tx(a,45,42,'$D$',bbox=dict(fc='#E7EFF3',ec='none',pad=.7))
 for x in [16,74]:seg(a,(x,24),(x,16),GRAY,.6)
 dim(a,(16,17),(74,17),'$L$')
 tx(a,49,10,r'$u_x=0$ at $x=0$     $u_y=0$ at $y=0$',NAVY,10.2)
 tx(a,49,4,'Traction-free hole  •  Fixed area',RED,10)
def hole(f):
 a=f.add_axes([.147,.315,.738,.603])
 q=np.loadtxt(root/'Biaxial_Hole_Replication_Data'/'fig6'/'Figure_06_contours.csv',skiprows=1,delimiter=',')
 assert abs(q[0,5]/q[-1,6]-.5064)<.00005
 for col,c,ls,t in [(1,GRAY,'--','Initial circle'),(3,'#AB710F',':','Infinite-plate ellipse'),(5,BLUE,'-','IGA optimum')]:
  a.plot(q[:,col],q[:,col+1],color=c,ls=ls,lw=1.4,label=t)
 a.plot(q[::25,7],q[::25,8],color=RED,mfc='white',ms=4,ls='',marker='o',label='Independent FE')
 a.set(aspect='equal',xlim=(-.01,.556),ylim=(-.01,.75),xlabel='$x/D$',ylabel='$y/D$')
 a.set_xticks([0,.2,.4]);a.set_yticks([0,.2,.4,.6]);clean_plot(a)
 f.text(.49,.95,r'$L/D=7$     $\alpha=0.50$',ha='center',fontsize=10.8)
 f.legend(loc='lower center',bbox_to_anchor=(.5,.068),ncol=2,fontsize=9.8)
 f.text(.5,.025,r'$r_x/r_y=0.5064$  (IGA and FE)',ha='center',fontsize=10.2)
def pressure(f):
 a=board(f)
 x,y,s=12,10,49
 for i,j,tag in [(0,0,'SW'),(0,1,'NW'),(1,1,'NE'),(1,0,'SE')]:
  a.add_patch(Rectangle((x+s*i/2,y+s*j/2),s/2,s/2,facecolor='#F6D3A3'if not i else '#DAE8F3',edgecolor='none'))
  tx(a,x+s*(i+.5)/2,y+s*(j+.5)/2,tag,sz=10.4)
 a.add_patch(Rectangle((x,y),s,s,ec=NAVY,lw=1,fill=False))
 for i in [0,1]:
  for j in [0,1]: a.add_patch(Rectangle((x+i*(s-1.54),y+j*(s-1.54)),1.54,1.54,color=NAVY))
 seg(a,(x,y+s/2),(x+s,y+s/2),GRAY,.7,'--');seg(a,(x+s/2,y),(x+s/2,y+s),GRAY,.7,'--')
 tx(a,36.5,64,'Load case 0011',NAVY,10.5)
 dim(a,(x,5),(x+s,5),'2 m');dim(a,(7,y),(7,y+s),'2 m',rot=90)
 tx(a,80,59,'Downward\npressure')
 for px in [71,80,89]:ar(a,(px,51),(px,44),BLUE,1.1)
 seg(a,(68,44),(92,44),NAVY,1.3)
 for yy,c,t in [(35,'#F6D3A3','10.31'),(26,'#DAE8F3','3.75')]:
  a.add_patch(Rectangle((65,yy-2),5,4,fc=c,ec=GRAY,lw=.5));tx(a,73,yy,t,NAVY,10.2,ha='left')
 tx(a,80,19,'kN/m²');tx(a,80,9,'16 load\npatterns',GRAY,9.6)
def bearings(f):
 a=board(f)
 tx(a,50,65,'Rigid bearing  (62.5 × 62.5 mm)',sz=10.6)
 a.add_patch(Rectangle((8,23),29,29,fc='#DCEAF3',ec=NAVY,lw=1))
 ar(a,(22.5,37.5),(44,37.5),GREEN,1.15);ar(a,(22.5,37.5),(22.5,59),GREEN,1.15)
 tx(a,44,33,r'$u_x$',GREEN,11);tx(a,28,58,r'$u_y$',GREEN,11)
 a.add_patch(Arc((22.5,37.5),17,17,theta1=20,theta2=240,color=GREEN,lw=1.1))
 ar(a,(16.05,31.95),(18.25,30.14),GREEN,1.05);tx(a,22.5,26,r'$\theta_z$',GREEN,10.6)
 tx(a,72,52,'Allowed',GREEN,10.4);tx(a,72,45,r'$u_x,\ u_y,\ \theta_z$',GREEN,11.0)
 tx(a,72,33,'Restrained',RED,10.4);tx(a,72,26,r'$u_z,\ \theta_x,\ \theta_y$',RED,11.0)
 seg(a,(8,18),(92,18),GRID,.8)
 tx(a,50,13,'Rigid-body restraints in the IGA model',sz=9.7)
 tx(a,50,6,r'SE: $u_x=u_y=0$      NE: $u_x=0$',sz=10.1)
def bezier(f):
 a=board(f)
 xf=lambda u:9+.082*u
 yf=lambda u:13+.19*u
 tx(a,50,66,'Half-span profile (mm)',sz=10.5)
 a.plot(xf(xx),yf(z0),lw=1.65,c=NAVY)
 X=np.array([62.5,312.5,674.,1000.]);Z=np.array([0,77,200,200])
 a.plot(xf(X),yf(Z),c=GRAY,ls='--',lw=.88)
 for i,(x,z) in enumerate(zip(xf(X),yf(Z))):
  a.plot(x,z,'o'if i in(0,3)else 's',color=NAVY if i in (0,3) else RED,ms=4.6)
  tx(a,x+[-5,-5,-6,2][i],z+[3,3,5,-5][i],f'$P_{i}$',NAVY if i in (0,3)else RED,10.1)
 for x in xf(X[[0,1,3]]):seg(a,(x,12),(x,9),GRAY,.6)
 for x,z in zip(xf(X)[:2],[0,77]):seg(a,(x,yf(z)),(x,11),GRAY,.65,':')
 for x,z in zip(xf(X)[2:],[200,200]):seg(a,(x,yf(z)),(x,58),GRAY,.65,':')
 seg(a,(xf(X[0]),13),(91,13),GRAY,.66)
 tx(a,14,5,'62.5',sz=9.4);tx(a,35,5,'312.5',sz=9.4);tx(a,91,5,'1000',sz=9.4)
 ar(a,(34.63,13),(34.63,27.4),RED,.95,'<->');tx(a,44,21,r'$200a$',RED,10.6)
 dim(a,(64.27,57),(91,57),r'$1000b$',RED)
 dim(a,(96,13),(96,51),'200',rot=90)
 tx(a,23,53,'Fixed ends',sz=9.8);tx(a,23,46,r'$P_0$ and $P_3$',sz=9.7)
panel(8,'a',plate,3.215);panel(8,'b',hole,3.215)
for j,fn in zip('abcdef',[lambda f:view(axes(f,(1,0),(0.,0.,1.,.985))),pressure,bearings,bezier,lambda f:final_groin(f,(1,0),2),lambda f:final_groin(f,(1,0),3)]):panel(9,j,fn)

# Read the numerical model and use the archived piecewise polynomial corner.
hatch=root/'data/hatch_corner'
profiles=['initial','axis_100','local_100','axis_200','local_200']
meta=[read(hatch/'finite_element'/f'{k}_h16p25/input.json') for k in profiles]
shapes=[np.pad(r['shape'],(0,4-len(r['shape']))) for r in meta]
q=np.linspace(0,1,2001)
nodes=np.r_[0,.025,np.arange(.1,.99,.1),.975,1.]
curv=np.cos(np.pi*nodes/2);curv[[0,-1]]=0
base=PPoly(np.array([np.diff(curv)/np.diff(nodes),curv[:-1]]),nodes).antiderivative(2)
unit=np.array([base(q),base(1-q)])/base(1.)
mode=BSpline.basis_element(np.linspace(0,1,5))
modes=mode(unit)/mode(.5)
def corner(v):
 return 1261*(unit*np.array(v[:2])[:,None]+modes*np.array(v[2:])[:,None])
coords=[corner(s) for s in shapes]
shift=[np.linalg.norm(c-coords[0],axis=0)for c in coords]
for v,c,h in zip(meta,coords,shift):
 assert np.allclose([c[0,-1],c[1,0]],v['fit']['axis_mm'])
 assert np.isclose(h.max(),v['fit']['maximum_seating_line_shift_mm'],atol=.004)
write(out/'Figure_10_profiles.csv',[['q']+[k+'_'+label for k in profiles for label in ['x-xc_mm','yc-y_mm','deviation_mm']]]+list(zip(q,*[t for c,h in zip(coords,shift)for t in [*c,h]])))
TEAL='#007868';GOLD='#9B6900';ORANGE='#CD8646';DECK='#C4DFEB';COAM='#F4C792'
# All plan dimensions in m. A reflected plan locates the sector, without imposing extra mechanical constraints.
X,Y=coords[0]/1000
X=X+3.645;Y=7.8-Y
def context(f):
 a=board(f)
 scale=1.93
 def xy(x,y):return 42+(np.asarray(x)-12.96)*scale,35+scale*np.asarray(y)
 a.add_patch(Rectangle(xy(0,-14.95),25.92*scale,29.9*scale,fc='#E9EFF2',ec=GRAY,lw=.9))
 a.add_patch(Rectangle(xy(0,0),12.96*scale,14.95*scale,fc='#86BED3',ec=BLUE,lw=.9))
 x=np.r_[X,25.92-X[::-1],25.92-X,X[::-1]]
 y=np.r_[Y,Y[::-1],-Y,-Y[::-1]]
 a.fill(*xy(x,y),fc='white',ec=NAVY,lw=1)
 for x,y in [(X,Y),(25.92-X,Y),(25.92-X,-Y),(X,-Y)]:a.plot(*xy(x,y),c=RED if x is X and y is Y else NAVY,lw=2.2)
 seg(a,xy(0,0),xy(25.92,0),GRAY,.65,'--');seg(a,xy(12.96,14.95),xy(12.96,-14.95),GRAY,.65,'--')
 tx(a,42,41,'Opening',sz=9.8, bbox=dict(fc='white',ec='none',pad=1))
 tx(a,29,13,'Deck',GRAY)
 label(a,'Modelled\nsector',xy(5.5,12.7),(82,60),BLUE)
 label(a,'Design\ncorner',xy(4.,7.42),(9,55),RED)
 label(a,'Coaming',xy(22.25,-4),(83,22))
 ar(a,(75,7),(89,7));ar(a,(75,7),(75,15));tx(a,92,7,'$x$');tx(a,71,16,'$y$')
def boundaries(f):
 a=board(f)
 sc=3.08
 xy=lambda x,y:(20+np.asarray(x)*sc,13+np.asarray(y)*sc)
 x=np.r_[0,3.645,X,12.96,12.96,0,0];y=np.r_[0,0,Y,7.8,14.95,14.95,0]
 a.fill(*xy(x,y),fc=DECK,ec=NAVY,lw=.95)
 a.plot(*xy(X,Y),c=RED,lw=2.45)
 seg(a,xy(0,0),xy(0,14.95),TEAL,1.5);seg(a,xy(0,0),xy(3.645,0),TEAL,1.5)
 tx(a,16,34,'Symmetry',TEAL,9.6,rotation=90)
 tx(a,27,9,'Symmetry',TEAL,9.5)
 tx(a,40,55,'Free edge',sz=9.5)
 dim(a,(20,64),(59.92,64),'12.960 m');dim(a,(9,13),(9,59.05),'14.950 m',rot=90)
 for t in [8,10.2,12.4,14.6]:ar(a,xy(12.96,t),xy(15.5,t),BLUE,1.15)
 tx(a,83,51,r'$u_x=2$ mm',BLUE,10.3);tx(a,83,44,r'$\theta_y=\theta_z=0$',BLUE,10.1)
 tx(a,40,46,'Deck',sz=10.3)
 label(a,'Design edge',xy(4.03,7.45),(53,29),RED)
 a.scatter(*xy(0,0),s=14,c=NAVY,zorder=4)
 label(a,'$u_z=0$ at origin',xy(0,0),(55,17))
 tx(a,76,8,'Opening',GRAY)
def section(f):
 a=board(f)
 # Local isometric view of the corner, cut across the adjacent straight segments.
 xp,yp=coords[0]/1000
 def iso(x,y,z=0):return 24+9.6*x-9.6*y,50-8*x-8*y+13*z
 x=np.r_[0,xp,1.67]; y=np.r_[1.72,yp,0]
 xp2=np.r_[x,1.67,1.72,0];yp2=np.r_[y,1.72,1.72,1.72]
 a.fill(*iso(np.r_[x,x[-1],-.93,-.54],np.r_[y,-.54,-.93,1.72]),fc=DECK,ec=BLUE,lw=.75)
 a.fill(*iso(np.r_[x,x[::-1]],np.r_[y,y[::-1]],np.r_[np.full(len(x),.6),np.full(len(x),-.6)]),fc=COAM,ec='#9B501E',lw=.85)
 a.plot(*iso(x,y),lw=1.6,c=RED);seg(a,(15,61),(23.5,56),BLUE,.7);tx(a,10,62,'Deck',BLUE)
 label(a,'Coaming',iso(1.12,.01,-.48),(37,24),col='#853C12')
 label(a,'Coupling interface',iso(.12,.70,0),(20,15),col=RED)
 seg(a,(48,9),(48,62),GRID,.7)
 tx(a,74,64,'Normal section',sz=10.4)
 seg(a,(53,32),(76,32),BLUE,2);seg(a,(76,11),(76,56),'#9D5526',2)
 a.plot(76,32,'o',color=RED,ms=4.8);a.plot(62,32,'o',mfc='white',mec=BLUE,ms=4.4,mew=1.15);a.plot(76,40,'s',ms=4.4,mfc='white',mec='#9D5526',mew=1.1)
 label(a,'100 mm above\nthe deck',(76,40),(62.5,51),'#8E471A',9.3)
 label(a,'90 mm\ninitially',(62,32),(62,21),BLUE,9.4)
 label(a,'$z=0$',(76,32),(89,28),RED)
 tx(a,87,54,'+600',sz=9.4);tx(a,87,12,'−600',sz=9.4);tx(a,87,6,'mm',sz=9.4)
def variables(f):
 a=board(f)
 # Actual 200 mm local coefficients; decompose the endpoint scaling and local terms.
 bx,by,hx,hy=shapes[-1]
 x0,y0=coords[0];xb,yb=corner([bx,by,0.,0.]);xl,yl=coords[-1]
 def tr(x,y):return 15+.033*x,11+.033*y
 a.plot(*tr(x0,y0),c=GRAY,ls='--',lw=1.15)
 a.plot(*tr(xb,yb),c=GOLD,lw=1.12,ls=':')
 a.plot(*tr(xl,yl),c=BLUE,lw=1.35)
 seg(a,(15,11),(15,58),GRAY,.65);seg(a,(15,11),(67,11),GRAY,.65)
 for xy0,xy1 in [((x0[-1],0),(xb[-1],0)),((0,y0[0]),(0,yb[0]))]:
  for u in [xy0,xy1]:a.plot(*tr(*u),'o',ms=3.8,color=RED)
 ar(a,(56.6,8),(63.25,8),RED,1)
 tx(a,60,4,r'$\beta_x$',RED,11.5)
 label(a,r'$\beta_y$',(15,53.3),(8,57),RED,11.5)
 for j,b in enumerate([np.argmin(abs(unit[0]-.5)),np.argmin(abs(unit[1]-.5))]):
  u=tr(xb[b],yb[b]);v=tr(xl[b],yl[b])
  target=(v[0],u[1]) if j==0 else (u[0],v[1])
  ar(a,u,target,TEAL,1.1)
  label(a,r'$\gamma_x$'if j==0 else r'$\gamma_y$',u,(48,32) if j==0 else (34,43),TEAL,11.3)
 tx(a,49,64,'Local design, 200 mm limit',sz=10.2)
 for yy,c,ls,s in [(55,GRAY,'--','Initial'),(49,GOLD,':','Scaling only'),(43,BLUE,'-','With local terms')]:
  seg(a,(53,yy),(61,yy),c,1.2,ls);tx(a,63,yy,s,sz=9.3,ha='left')
 tx(a,21,5,'$x-x_c$',sz=10);tx(a,7,30,'$y_c-y$',rotation=90,sz=10);tx(a,77,24,r'$\beta_x=1.159$',GRAY,9.5);tx(a,77,18,r'$\beta_y=1.025$',GRAY,9.5)
def compare(f):
 a=f.add_axes([.145,.195,.60,.763])
 a.set_aspect('equal')
 a.set(xlim=(-.035,1.56),ylim=(-.035,1.56),xlabel='$x-x_c$ (m)',ylabel='$y_c-y$ (m)')
 a.set_xticks([0,.5,1.,1.5]);a.set_yticks([0,.5,1.,1.5])
 a.add_patch(Rectangle((.45,.45),1.2,1.2,fc='#E5F1E2',ec=TEAL,ls=':',lw=.95))
 a.text(.99,1.04,'Cargo\nenvelope',color='#2D614A',ha='center',va='center',fontsize=9.6)
 for k,c,ls,name in [(0,GRAY,'--','Initial'),(3,RED,'-.','Axis'),(4,BLUE,'-','Local')]:
  x,y=coords[k]/1000
  a.plot(x,y,c=c,ls=ls,label=name,lw=1.42)
  a.plot([x[0],x[-1]],[y[0],y[-1]],'o',ms=3.4,mfc='white',mec=c,clip_on=False,zorder=8)
 a.text(.084,1.41,'$q=0$',fontsize=9.5)
 a.text(1.09,.14,'$q=1$',fontsize=9.5)
 a.legend(loc='center left',bbox_to_anchor=(1.01,.50),handlelength=1.35,fontsize=9.6,labelspacing=.6)
 f.text(.858,.806,'200 mm\nlimit',fontsize=10,ha='center',va='center')
def change(f):
 a=axes(f,(1,0),(.168,.195,.796,.758));clean_plot(a)
 for i,c,ls,mark in [(1,GOLD,':','^'),(2,TEAL,'-','D'),(3,RED,'-.','v'),(4,BLUE,'-','s')]:
  a.plot(q,shift[i],lw=1.35,color=c,ls=ls,marker=mark,markevery=(i*60,325),ms=3.55,mfc='white',mew=1,label=('Axis' if i%2 else 'Local')+(' 100'if i<3 else ' 200'))
 a.set(xlim=(0,1),ylim=(-4,275),xlabel='Curve parameter $q$',ylabel='In-plane deviation (mm)')
 a.set_xticks([0,.25,.5,.75,1]);a.set_yticks([0,50,100,150,200])
 a.legend(loc='upper center',ncol=2,fontsize=9.3,handlelength=1.8,columnspacing=1.05)
for j,fn in zip('abcdef',[context,boundaries,section,variables,compare,change]):panel(10,j,fn)

f=plt.figure(figsize=(5.52,.42))
items=[Line2D([],[],c=col,lw=1.15,ls=ls,marker=mk,markersize=3.65,mfc='white',mew=.95,label=nm)for col,ls,mk,nm in zip((GRAY,GOLD,TEAL,RED,BLUE),('--',':','-','-.','-'),('o','^','D','v','s'),('Initial','Axis, 100 mm','Local, 100 mm','Axis, 200 mm','Local, 200 mm'))]
f.legend(handles=items,ncol=5,loc='center',bbox_to_anchor=(.5,.722),fontsize=8.22,handlelength=1.58,handletextpad=.32,columnspacing=.95)
f.text(.5,.20,'16.25 mm mesh: lines in (a, b) and filled symbols in (c, d)      32.5 mm mesh: open symbols',va='center',ha='center',fontsize=8.25)
for ext in ('pdf','png'):f.savefig(out/('Figure_11_key.'+ext),dpi=600)
plt.close(f)
