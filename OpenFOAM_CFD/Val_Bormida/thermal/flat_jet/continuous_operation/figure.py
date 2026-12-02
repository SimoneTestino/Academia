"""One common-scale quantitative vertical section of each 3D laboratory solution."""
from pathlib import Path
import sys
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"text.usetex": True, "font.family":"serif", "font.serif":["Computer Modern Roman"],
                     "text.latex.preamble": r"\usepackage[T1]{fontenc}\usepackage{lmodern}"})
from matplotlib.colors import LinearSegmentedColormap, PowerNorm
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]))
from volume import field
def figure():
    fig,axes=plt.subplots(1,3,figsize=(11.8,4.1),sharey=True)
    fig.subplots_adjust(left=.058,right=.965,top=.76,bottom=.245,wspace=.07)
    fig.patch.set_facecolor("#fbf7ed")
    fig.text(.056,.92,"Banco a sorgente continua · effetto della temperatura esterna",fontweight="bold",fontsize=17,color="#312821")
    fig.text(.056,.855,"Sezione verticale centrale del tracciante diluito. Vento 0,7 m/s, uscita a 38,85 °C, campo a 120 s.",fontsize=10,color="#514333")
    cmap=LinearSegmentedColormap.from_list("Living",["#fbf7ed","#e3e5cc","#a5bd87","#648c62","#345c47","#203f32"])
    for ax,ambient in zip(axes,(294,300,306)):
        case=HERE/"runs"/f"A{ambient}"
        centres=field(case/"0/C",47976,3);marker=field(case/"120/marker",47976,1)
        ix,iy,iz=np.rint((centres-[0,-3,0])/.3-.5).astype(int).T
        grid=np.full((40,20,60),np.nan)
        grid[iz,iy,ix]=marker
        # The y=0 plane is midway between two symmetric cell-centre planes.
        section=(grid[:,9,:]+grid[:,10,:])/2
        im=ax.imshow(section,origin="lower",extent=(0,18,0,12),cmap=cmap,norm=PowerNorm(.5,vmin=0,vmax=1),interpolation="bilinear", interpolation_stage="data")
        ax.add_patch(Rectangle((4.8,0),.6,1.8,color="#5b5146"))
        ax.set_title(f"Aria a {ambient-273.15:.2f} °C".replace(".",","),loc="left",color="#352c23",fontsize=11,fontweight="semibold")
        ax.set_facecolor("#fbf7ed");ax.spines[['top','right']].set_visible(False)
        ax.tick_params(labelsize=8,colors="#534634");ax.set_xticks([0,5,10,15]);ax.set_yticks([0,3,6,9,12])
        ax.set_xlabel("Distanza lungo il banco (m)",fontsize=8)
    axes[0].set_ylabel("Quota (m)",fontsize=9)
    colorbar=fig.colorbar(im,cax=fig.add_axes([.113,.13,.32,.022]),orientation="horizontal")
    ticks=[0,.01,.05,.1,.25,.5,1];colorbar.set_ticks(ticks,labels=["0","0,01","0,05","0,1","0,25","0,5","1"]);colorbar.ax.tick_params(labelsize=7)
    fig.text(.46,.129,r"$C/C_0$ · scala cromatica a radice quadrata",fontsize=8,color="#463a2e")
    fig.text(.056,.034,"Banco numerico indipendente, OpenFOAM v2512. Griglia 0,30 m. Simone Testino · ColivingLiguria · SKEC BIM.",fontsize=8,color="#61513f")
    for ext in ("png","pdf"):fig.savefig(HERE/("section-ambient-it."+ext),dpi=180,facecolor=fig.get_facecolor())
    plt.close(fig)
if __name__=="__main__":figure()
