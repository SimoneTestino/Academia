"""Generate bilingual scientific maps using Latin Modern from the LaTeX distribution."""
from pathlib import Path
import json
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.ticker import FixedLocator
HERE=Path(__file__).resolve().parent
for parent in HERE.parents:
    if (parent/"Publications/plot_typography.py").is_file():
        sys.path.insert(0,str(parent/"Publications"));break
from plot_typography import apply
apply()
raw=np.load(HERE/"comparison-10m.npz")
verified=json.loads((HERE/"verification.json").read_text())
lang={"it":("Quanto cambia il vento dimezzando il passo della griglia?",
            "Vento orizzontale a 10 m dal terreno · 10 gennaio 2022, 16 UTC","Griglia a 500 m","Griglia a 250 m",
            "Differenza (250 − 500 m)","Nord dal bordo (km)","Est dal bordo (km)","Velocità orizzontale (m/s)","Differenza (m/s)",
            "Stessi 3.600 supporti di 500 × 500 m su un dominio di 30 × 30 km. I vettori a 250 m sono mediati prima del calcolo del modulo."),
      "en":("How sensitive is the wind to halving the grid spacing?",
            "Horizontal wind 10 m above terrain · 10 January 2022, 16 UTC","500 m grid","250 m grid",
            "Difference (250 − 500 m)","North from boundary (km)","East from boundary (km)","Horizontal speed (m/s)","Difference (m/s)",
            "The 3,600 matched supports each cover 500 × 500 m in a 30 × 30 km domain. Fine vectors are averaged before computing speed.")}
speed=LinearSegmentedColormap.from_list("speed",["#fff8e7","#ded9ae","#9aa784","#59715b","#2f4737"])
change=LinearSegmentedColormap.from_list("delta",["#385b4d","#9eb5a5","#fff8e7","#d1a183","#7c4328"])
for language,labels in lang.items():
    f=plt.figure(figsize=(11.2,5.25));f.subplots_adjust(left=.071,right=.977,top=.75,bottom=.33,wspace=.25)
    f.text(.071,.925,labels[0],fontsize=23,weight="bold")
    f.text(.071,.86,labels[1],fontsize=13)
    axs=f.subplots(1,3,sharey=True)
    for i,(ax,key) in enumerate(zip(axs,("coarse","fine","delta"))):
        a,b=(0,12) if i<2 else (-2.1,2.1)
        p=ax.imshow(raw[key],origin="lower",extent=[0,30,0,30],vmin=a,vmax=b,cmap=speed if i<2 else change,
                    interpolation="nearest",rasterized=True)
        ax.set_title(labels[2+i].replace("−","$-$"),loc="left",fontsize=13)
        ax.set_xlabel(labels[6]);ax.set_xticks([0,10,20,30]);ax.set_yticks([0,10,20,30])
        if i==0:ax.set_ylabel(labels[5])
        if i==1:
            bar=f.colorbar(p,cax=f.add_axes([.09,.195,.512,.024]),orientation="horizontal",ticks=np.arange(0,13,2));bar.set_label(labels[7])
        if i==2:
            bar=f.colorbar(p,cax=f.add_axes([.702,.195,.245,.024]),orientation="horizontal",ticks=[-2,-1,0,1,2]);bar.set_label(labels[8])
    f.text(.071,.046,labels[9],fontsize=10)
    for suffix in ("pdf","png"):
        f.savefig(HERE/f"comparison-{language}.{suffix}",dpi=160,facecolor="#fffdf7",backend="pgf" if suffix=="pdf" else "agg")
    plt.close(f)
