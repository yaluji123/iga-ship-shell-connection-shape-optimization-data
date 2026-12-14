"""Figure S1. Compare static clearance, its lower bound and post-evaluation stresses."""
from pathlib import Path
import csv
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager
from matplotlib.lines import Line2D
import numpy as np
base=Path(__file__).resolve().parent
font_manager.findfont('Times New Roman',fallback_to_default=False)
plt.rcParams.update({'font.family':'Times New Roman','font.size':10.5,'pdf.fonttype':42,'axes.linewidth':.75,'legend.frameon':False,'axes.axisbelow':True,'xtick.major.size':3,'ytick.major.size':3,'legend.borderaxespad':.2})
with (base/'cargo_geometry.csv').open() as h:g=list(csv.DictReader(h))
with (base/'path_comparison.csv').open() as h:p=list(csv.DictReader(h))
blue='#165290';red='#b13b21';green='#007263';grey='#71808b'
def draw(f,l,i):
    ax=f.add_axes([(i*.002+l[0]+.16*l[1]),.235,.8*l[1],.725])
    x=np.arange(5)
    if not i:
        low=np.array([float(a['bound_mm']) for a in g])
        hi=np.array([float(a['static_gap_mm']) for a in g])
        ax.vlines(x,low,hi,lw=1,color='#96a9b6')
        ax.scatter(x,hi,marker='D',s=24,color=blue,label='Static gap',zorder=5)
        ax.scatter(x,low,marker='o',s=23,facecolor='white',edgecolor=red,label='Lower bound',zorder=5)
        ax.set_xticks(x,['Initial','Axis\n100','Local\n100','Axis\n200','Local\n200'])
        ax.set(xlim=(-.45,4.45),ylim=(0,166),ylabel='Clearance (mm)',xlabel='Design and deviation limit (mm)')
        ax.set_yticks([0,30,60,90,120,150])
        ax.legend(loc='upper center',ncol=2,fontsize=9.5,handletextpad=.25,handlelength=1.3,columnspacing=.8)
    else:
        for m,fill,label,delta in [(32.5,'white','32.5 mm',-.10),(16.25,blue,'16.25 mm',.10)]:
            a={x['profile']:x for x in p if float(x['mesh_mm'])==m}
            for j,k in enumerate(('material_KS_MPa','normal90_KS_MPa','deck_joint_MPa')):
                v=[float(a['local_'+z][k])-float(a['axis_'+z][k]) for z in ('100','200')]
                u=np.array([j,4+j])+delta
                ax.vlines(u,0,v,color=blue,lw=1.1)
                ax.plot(u,v,'o',mfc=fill,mec=blue,ms=5.3,label=label if j==0 else None)
        ax.axhline(0,c=grey,lw=.8)
        ax.axvline(3,c=grey,lw=.7,ls='--')
        ax.set(xlim=(-.62,6.62),ylim=(-2.85,1.93),ylabel='Local minus Axis (MPa)')
        ax.set_yticks([-2,-1,0,1])
        ax.set_xticks([0,1,2,4,5,6],['M','N','J']*2)
        ax.legend(loc='upper center',ncol=2,handletextpad=.35,handlelength=1.0,fontsize=9.5)
        for t,xx in [('100 mm',1),('200 mm',5)]:ax.text(xx,-.228,t,ha='center',transform=ax.get_xaxis_transform())
    ax.grid(axis='y',lw=.5,color='#d6dfe7')
if __name__=='__main__':
    for j in range(2):
        fig=plt.figure(figsize=(3.4,2.52));draw(fig,(0,1),j)
        fig.savefig(base/f'Figure_S1{"ab"[j]}.png',dpi=600);fig.savefig(base/f'Figure_S1{"ab"[j]}.pdf');plt.close(fig)
    fig=plt.figure(figsize=(6.8,2.52))
    for j in range(2):
        draw(fig,(j*.5,.5),j)
        fig.text(.005+.5*j,.974,'(a)' if j==0 else '(b)',va='top',fontsize=10.5,fontweight='bold')
    fig.savefig(base/'Figure_S1.pdf');fig.savefig(base/'Figure_S1.png',dpi=165);plt.close(fig)
