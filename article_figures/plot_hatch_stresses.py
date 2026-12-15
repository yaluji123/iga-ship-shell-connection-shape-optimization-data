"""Plot Figure 11 from the archived path stresses and connection peaks."""
import csv
import sys
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt, font_manager
from matplotlib.lines import Line2D

font_manager.findfont("Times New Roman", fallback_to_default=False)
plt.rcParams.update({"font.family":"Times New Roman", "font.size":9.5,
    "mathtext.fontset":"stix", "pdf.fonttype":42, "axes.linewidth":.72,
    "axes.axisbelow":True, "axes.labelpad":2, "xtick.major.size":3, "ytick.major.size":3})
folder=Path(__file__).resolve().parents[1]/"data"/"hatch_corner"
out=Path(sys.argv[1]) if len(sys.argv)>1 else Path("plots")
out.mkdir(exist_ok=True,parents=True)
def rows(name):
    with (folder/name).open(encoding="utf-8-sig",newline="") as source:
        return list(csv.DictReader(source))
paths=rows("figure13_stress_profiles.csv")
peaks=rows("junction_and_projection/junction_peaks.csv")
assert len(paths)==410 and len(peaks)==10
cases=["initial","axis_100","local_100","axis_200","local_200"]
labels=["Initial","Axis, 100 mm","Local, 100 mm","Axis, 200 mm","Local, 200 mm"]
styles=list(zip(["#526574","#9B6900","#007868","#B23920","#215C99"],
                ["--",":","-","-.","-"],["o","^","D","v","s"]))
def panel(ax,n):
    ax.grid(axis="both" if n<2 else "y",color="#DCE3E9",lw=.52)
    for i,key in enumerate(cases):
        color,style,marker=styles[i]
        if n<2:
            field=["deck_vm_MPa","coaming_plotted_vm_MPa"][n]
            for size in (16.25,32.5):
                group=sorted((r for r in paths if r["shape"]==key and float(r["corner_target_size_mm"])==size),key=lambda r:float(r["q"]))
                assert len(group)==41
                q=[float(r["q"]) for r in group]
                y=[float(r[field]) for r in group]
                if size==16.25:
                    ax.plot(q,y,style,lw=1.42,color=color)
                else:
                    indices=sorted(set(range(0,41,5))|{y.index(max(y))})
                    ax.plot([q[j] for j in indices],[y[j] for j in indices],color=color,ls="none",marker=marker,ms=3.9,mfc="none",mew=.85)
        else:
            field=["deck_joint_peak_MPa","coaming_root_peak_MPa"][n-2]
            yc,yf=[float(next(r for r in peaks if r["shape"]==key and float(r["corner_size_mm"])==size)[field]) for size in (32.5,16.25)]
            ax.plot([i,i],[yc,yf],lw=1,color=color,alpha=.65)
            for value,fc in ((yc,"white"),(yf,color)):
                ax.plot(i,value,marker=marker,ms=5.5,mfc=fc,mec=color,mew=1.05)
    ax.set_ylabel("von Mises stress (MPa)")
    if n<2:
        ax.set_xticks([0,.25,.50,.75,1])
        ax.set(xlim=(0,1),ylim=(4,66.5),xlabel="Common curve parameter $q$")
    else:
        ax.set(xlim=(-.48,4.48),xlabel="Design, contour deviation limit (mm)")
        ax.set_ylim(*[(65,82),(125,164)][n-2])
        ax.set_xticks(range(5),[s.replace(", ","\n").replace(" mm","") for s in labels])
        ax.tick_params(axis="x",length=0)
def save(f,stem):
    for ext in ["pdf","png"]:
        f.savefig(out/(stem+"."+ext),dpi=450)
    plt.close(f)
titles=["(a) Deck offset path","(b) Coaming offset path","(c) Deck-side junction nodal peak","(d) Coaming-side junction nodal peak"]
for j in range(4):
    f=plt.figure(figsize=(3.4,2.3))
    panel(f.add_axes([.185,.222 if j<2 else .285,.77,.72 if j<2 else .65]),j)
    save(f,"Figure_11"+chr(97+j)+"_panel")
f=plt.figure(figsize=(6.9,5.65))
for j,title in enumerate(titles):
    off=.5*(j%2)
    y=.687 if j<2 else .231
    panel(f.add_axes([off+.092,y,.385,.292 if j<2 else .261]),j)
    f.text(off+.25,.56 if j<2 else .091,title,ha="center",va="center",fontsize=10.3)
keys=[Line2D([],[],color=c,ls=l,marker=m,ms=4.4,lw=1.3,mfc="white",label=t) for (c,l,m),t in zip(styles,labels)]
f.legend(handles=keys,ncol=5,loc="center",bbox_to_anchor=(.5,.049),frameon=False,fontsize=9.2,handlelength=1.5,columnspacing=1.0,handletextpad=.4)
f.text(.5,.011,"16.25 mm mesh: lines in (a, b) and filled symbols in (c, d)     32.5 mm mesh: open symbols",ha="center",fontsize=9)
save(f,"Figure_11")
