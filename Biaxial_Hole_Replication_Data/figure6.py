"""Publication figure for the fixed-area biaxial hole benchmark."""
from pathlib import Path
import argparse,csv,json
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Circle, Rectangle
from independent_q2 import tangents

MM=1/25.4
PANEL=71.48
HEIGHT=61.
GAP=3.
CAPTION=8.

for name in ("times.ttf","timesi.ttf"):
    f=Path("C:/Windows/Fonts")/name
    if f.is_file():font_manager.fontManager.addfont(str(f))
mpl.rcParams.update({"font.family":"Times New Roman","font.size":8.5,
                     "mathtext.fontset":"stix",
                     "axes.linewidth":.65,"pdf.fonttype":42,"svg.fonttype":"none",
                     "xtick.major.width":.6,"ytick.major.width":.6})


def geometry(fig,left,bottom,width,height):
    ax=fig.add_axes([left+.105*width,bottom+.1*height,.80*width,.86*height])
    ax.set_aspect("equal")
    ax.set_xlim(-1.65,1.65);ax.set_ylim(-1.59,1.66);ax.axis("off")
    col="#243e4d"
    ax.add_patch(Rectangle((-1,-1),2,2,fc="#d7e5ea",ec=col,lw=.85))
    ax.add_patch(Circle((0,0),.25,fc="white",ec=col,lw=.85))
    ax.plot([-1,1],[0,0],lw=.55,ls=(0,(4,3)),c=".51",zorder=2)
    ax.plot([0,0],[-1,1],lw=.55,ls=(0,(4,3)),c=".51",zorder=2)
    ax.add_patch(Circle((0,0),.25,fc="white",ec=col,lw=.85,zorder=4))
    for k in np.linspace(-.83,.83,6):
        for side in (-1,1):
            for a,b in [((k,side),(k,side*1.29)),((side,k),(side*1.24,k))]:
                ax.annotate("",b,a,arrowprops=dict(arrowstyle="-|>",color="#286b88",lw=.62,
                                                   mutation_scale=6,shrinkA=0,shrinkB=0))
    ax.text(0,1.375,r"$\sigma_{yy}$",ha="center",va="bottom",color=col)
    ax.text(1.31,0,r"$\sigma_{xx}$",ha="left",va="center",color=col)
    ax.text(-.09,-.10,r"$D$",ha="center",va="top",zorder=5)
    ax.annotate("",(-.25,-.063),(.25,-.063),zorder=5,
                arrowprops=dict(arrowstyle="<->",color=col,lw=.55,shrinkA=0,shrinkB=0))
    ax.plot([-1,-1],[-1.19,-1.49],c=col,lw=.5)
    ax.plot([1,1],[-1.19,-1.49],c=col,lw=.5)
    ax.annotate("",(-1,-1.435),(1,-1.435),arrowprops=dict(arrowstyle="<->",color=col,lw=.55,shrinkA=0,shrinkB=0))
    ax.text(0,-1.435,r"$L$",ha="center",va="center",bbox=dict(facecolor="white",edgecolor="none",pad=1.2))
    ax.text(1.045,.042,"x",fontstyle="italic",fontsize=8)
    ax.text(.045,1.07,"y",fontstyle="italic",fontsize=8)


def contours(fig,left,bottom,width,height,coeff_iga,coeff_fe):
    ax=fig.add_axes([left+.14*width,bottom+.33*height,.83*width,.625*height])
    phi=np.linspace(0,np.pi/2,301)
    x,y=np.cos(phi),np.sin(phi)
    a=.5*np.sqrt(.5);b=.5/np.sqrt(.5)
    ra=(x*x/a**2+y*y/b**2)**(-.5)
    riga=tangents(phi,np.asarray(coeff_iga))[0]
    rfe=tangents(phi,np.asarray(coeff_fe))[0]
    ax.plot(.5*x,.5*y,ls="--",c="#606972",lw=.95,label="Initial circle")
    ax.plot(ra*x,ra*y,ls=":",c="#ac6d16",lw=1.55,label="Infinite-plate ellipse")
    ax.plot(riga*x,riga*y,c="#176781",lw=1.10,label="IGA")
    ax.plot((rfe*x)[::30],(rfe*y)[::30],ls="none",marker="o",ms=2.5,mfc="white",mew=.75,
            c="#a04238",label="Independent FE")
    ax.set(xlabel=r"$x/D$",ylabel=r"$y/D$",xlim=(-.014,.555),ylim=(-.018,.771),aspect="equal")
    ax.set_xticks([0,.2,.4]);ax.set_yticks([0,.2,.4,.6])
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(alpha=.22)
    ax.legend(ncol=2,loc="lower center",frameon=False,fontsize=7.4,handletextpad=.55,columnspacing=.85,
              bbox_to_anchor=(left+.53*width,bottom+.008*height),bbox_transform=fig.transFigure)
    return np.column_stack([phi,.5*x,.5*y,ra*x,ra*y,riga*x,riga*y,rfe*x,rfe*y])


def main(out,c_iga,c_fe):
    out.mkdir(parents=True,exist_ok=True)
    realw=2*PANEL+GAP
    def save(fig,name):
        for ext in ("pdf","svg","png"):
            fig.savefig(out/f"{name}.{ext}",dpi=600 if ext=="png" else None,facecolor="white")
        plt.close(fig)
    for tag in ("a","b"):
        f=plt.figure(figsize=(PANEL*MM,HEIGHT*MM))
        if tag=="a":geometry(f,0,0,1,1)
        else:record=contours(f,0,0,1,1,c_iga,c_fe)
        save(f,f"Hole_benchmark{tag}")
    with (out/"Hole_benchmark_contours.csv").open("w",encoding="utf8",newline="") as fp:
        w=csv.writer(fp)
        w.writerow(["polar_angle_rad","initial_x_over_D","initial_y_over_D","analytic_x_over_D","analytic_y_over_D",
                    "IGA_x_over_D","IGA_y_over_D","FE_x_over_D","FE_y_over_D"])
        w.writerows(record)
    fig=plt.figure(figsize=(realw*MM,(HEIGHT+CAPTION)*MM))
    h=HEIGHT/(HEIGHT+CAPTION)
    geometry(fig,0,1-h,PANEL/realw,h)
    contours(fig,(PANEL+GAP)/realw,1-h,PANEL/realw,h,c_iga,c_fe)
    for x,s in [(PANEL/2,"(a) Problem definition"),(1.5*PANEL+GAP,"(b) Optimized hole profiles")]:
        fig.text(x/realw,.036,s,ha="center",va="center")
    save(fig,"Hole_benchmark")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("out",type=Path)
    p.add_argument("vectors",type=Path,help="JSON with IGA and FE coefficient arrays")
    a=p.parse_args()
    d=json.loads(a.vectors.read_text())
    main(a.out,d["IGA"],d["FE"])
