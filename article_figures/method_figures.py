from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon,FancyBboxPatch,FancyArrowPatch
from matplotlib import font_manager
import numpy as np
font_manager.findfont('Times New Roman',fallback_to_default=False)
mpl.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'custom','mathtext.rm':'Times New Roman','mathtext.it':'Times New Roman:italic','mathtext.bf':'Times New Roman:bold','pdf.fonttype':42,'ps.fonttype':42,'font.size':10.8,'text.color':'#17354a','savefig.facecolor':'white'})
import sys
out=Path(sys.argv[1]) if len(sys.argv)>1 else Path('method_figures')
out.mkdir(exist_ok=True,parents=True)
ink='#163651';red='#B23920';gr='#526574';teal='#007163';blue='#315F86';pale='#D6E9F4';green='#C4E6DF';brow='#A26326';tan='#F5D6AD'
def canvas(f,x,y,w,h):
 a=f.add_axes((x,y,w,h));a.set(xlim=(0,100),ylim=(0,60));a.set_axis_off();return a
def txt(a,x,y,s,c=ink,size=10.5,**kw):
 a.text(x,y,s,fontsize=size,ha='center',va='center',color=c,zorder=20,**kw)
def lab(a,at,xy,s,c=ink):
 a.annotate(s,xy,xytext=at,ha='center',va='center',fontsize=10.6,color=c,arrowprops=dict(arrowstyle='-',color=c,shrinkA=1.6,shrinkB=1,lw=.8),zorder=19)
def ln(a,x,y,c=ink,ls='-',lw=1,z=5):
 a.plot(x,y,color=c,ls=ls,lw=lw,zorder=z,solid_capstyle='round')
def arrow(a,p,q,c=ink):
 a.add_patch(FancyArrowPatch(p,q,arrowstyle='-|>',mutation_scale=9,shrinkA=0,shrinkB=0,color=c,lw=.95,zorder=14))
def skin(a,fun,face,col,level=2,n=6):
 u=np.linspace(0,1,101)
 x,y=fun(u,0);xx,yy=fun(u,1)
 a.fill(np.r_[x,xx[::-1]],np.r_[y,yy[::-1]],color=face,ec=col,lw=.85,zorder=level)
 for t in np.linspace(0,1,n+1)[1:-1]:
  ln(a,*fun(u,t),col,'-',.32,level+.3)
 for t in np.linspace(0,1,11)[1:-1]:
  ln(a,*fun(t,u),col,'-',.32,level+.3)
def panel(a,j):
 u=np.linspace(0,1,151);b=lambda q:4*q*(1-q)
 if j<2:
  def patch(q,v,k):
   return 12+71*q+k*10*v,20+7*q+(23 if k==1 else -15)*v+(2+11*(j==1)*(1-v))*b(q)
  skin(a,lambda q,v:patch(q,v,1),pale,blue)
  skin(a,lambda q,v:patch(q,v,-1),tan,brow)
  ln(a,*patch(u,0,1),red,lw=2.1,z=9)
  if j:
   ln(a,12+71*u,20+7*u+2*b(u),gr,'--',1.2,8)
   arrow(a,(46,26),(46,35),ink)
   lab(a,(77,5),(60,26.5),'Initial edge',gr)
   lab(a,(36,55),patch(.34,0,1),'Reshaped edge',red)
   txt(a,76,42,'A',blue,11);txt(a,24,17,'B',brow,11)
  else:
   lab(a,(33,54),patch(.41,0,1),'Common edge',red)
   txt(a,69,39,'Shell A',blue);txt(a,40,14,'Shell B',brow)
 elif j<4:
  def xy(q,v):
   return 21+66*q+6*v,24+6*q+v*20+(2+8*(j==3))*b(q)
  def plate(q,v):
   x,y=xy(q,0)
   return x-16*v,y-16*v-8*(j==3)*v*b(q)
  skin(a,lambda q,v:xy(q,2*v-1),tan,brow,2,10)
  skin(a,plate,pale,blue,4)
  ln(a,*xy(u,0),red,lw=2.1,z=8)
  if j==3:
   ln(a,21+66*u,24+6*u+2*b(u),gr,'--',1.12,9)
   lab(a,(62,4),(69,30),'Initial joint',gr)
   arrow(a,(52,29.3),(52,36.5))
   lab(a,(24,55),xy(.27,0),'Reshaped joint',red)
   txt(a,74,44,'B',brow);txt(a,33,21,'A',blue)
  else:
   lab(a,(23,52),xy(.2,0),'Edge of A',red)
   txt(a,33,17,'Shell A',blue)
   txt(a,64,40,'Shell B',brow)
   lab(a,(58,5),xy(.76,-.74),'B continues below A',brow)
 else:
  if j==4:
   def surface(q,v):return 9+71*q+12*v,10+6*q+36*v+11*b(q)*(1-v)*(1-2*v)
   skin(a,surface,tan,brow,2,8)
   txt(a,49,40,'Shell B',brow,10.5,bbox=dict(facecolor=tan,edgecolor='none',pad=.4))
   ln(a,*surface(u,0),red,lw=2,z=9)
   ln(a,*surface(u,.5),teal,lw=1.85,z=10)
   ln(a,9+71*u,10+6*u,gr,'--',1.05,9)
   lab(a,(67,54),surface(.72,.5),'Fixed attachment',teal)
   lab(a,(23,54),surface(.34,0),'Design edge',red)
   arrow(a,(44,14),(44,23),ink)
   lab(a,(50,5),(46,13),'Initial edge',gr)
  else:
   t=np.linspace(0,1,201);x=12+77*t
   y=41-22*t
   ln(a,x,y,gr,'--',1.05)
   for f,c in [((1-t)*(1-2*t),ink),((1-t)*(1-2*t)*(1+4*t),'#995718')]:
    ln(a,x,y+11*f,c,lw=1.7)
   a.scatter([12],[52],s=27,c=red,zorder=10);a.scatter([12+77/2],[41-22/2],s=27,c=teal,zorder=10)
   lab(a,(32,55),(12,52),'Same design edge',red)
   lab(a,(19,19),(12+77/2,41-22/2),'Fixed line',teal)
   lab(a,(71,45),(63,26.4),'Initial section',gr)
   lab(a,(62,9),(66,21),'Two extensions',ink)
   txt(a,51,3,'Section across shell B',gr,9.5)
def save(f,n):
 for e in ('pdf','png'):f.savefig(out/(n+'.'+e),dpi=600)
 f.savefig(out/(n+'_view.png'),dpi=154);plt.close(f)
heads=['Two shells with a common edge','Both panels follow the new edge','A plate edge on a continuous shell','Both members follow the new joint','A second attachment held fixed','Two shapes of shell B']
for i in range(6):
 f=plt.figure(figsize=(3.36,2.01));panel(canvas(f,0,0,1,1),i);save(f,'Figure_01'+chr(i+97)+'_panel')
f=plt.figure(figsize=(6.72,6.72))
for i in range(6):
 x=(i%2)/2;y=(2-i//2)/3
 panel(canvas(f,x,y+.035,.5,.296),i)
 f.text(x+.25,y+.016,'('+chr(i+97)+') '+heads[i],ha='center',va='center',fontsize=10.45)
save(f,'Figure_01')
def flow():
 f=plt.figure(figsize=(6.7,5.75))
 ink=teal=blue='black'
 a=canvas(f,0,0,1,1);a.set(xlim=(0,120),ylim=(0,103))
 def box(x,y,w,h,s,c=ink,fc='white',sz=11.3):
  a.add_patch(FancyBboxPatch((x-w/2,y-h/2),w,h,boxstyle='round,pad=0.02,rounding_size=1.15',ec=c,fc=fc,lw=.92))
  txt(a,x,y,s,c,sz)
 box(49,97,64,9,'Choose the joint curve, surface updates\nand fixed attachments')
 box(49,83,84,10,'Update the joint curve and both shell geometries.\nEvaluate geometric constraints.',teal,'white')
 box(49,68,84,10,'Update the material domains and membrane projections.\nAssemble shell and interface stiffnesses.')
 box(49,54,84,9,'Solve for equilibrium and evaluate structural responses.')
 box(49,38,90,13,'Differentiate the shell stiffness, interface tractions and\nrecovered stresses, including the projection terms.\nSolve the adjoint equations and form the gradients.',teal,'white')
 for start,end in [(92.5,88),(78,73),(63,58.5),(49.5,44.5),(31.5,28.5),(13.5,9)]:arrow(a,(49,start),(49,end),ink)
 a.add_patch(Polygon([[49,28.5],[76,21],[49,13.5],[22,21]],closed=True,ec=ink,fc='white',lw=1))
 txt(a,49,21,'Converged and feasible?',ink,11.1)
 box(49,5,66,8,'Report the geometry and verify the responses.')
 txt(a,54,11.45,'Yes',teal,10.5)
 box(105,21,26,13,'Update the\\ndesign variables\\nwith SLSQP'.replace('\\n','\n'),blue,'white',10.5)
 arrow(a,(76,21),(92,21),ink);txt(a,84,23.6,'No',ink,10.5)
 ln(a,[105,105,94],[27.5,83,83],ink,lw=.95);arrow(a,(94,83),(91,83),ink)
 save(f,'Figure_02')
flow()
