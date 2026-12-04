"""Draw the native vertical centre-plane and verified errors with the LaTeX font family."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm

HERE=Path(__file__).resolve().parent
plt.rcParams.update({'text.usetex':True,'font.family':'serif','font.serif':['Computer Modern Roman'],
    'text.latex.preamble':r'\usepackage[T1]{fontenc}\usepackage{lmodern}','text.color':'#332820','axes.labelcolor':'#332820',
    'axes.edgecolor':'#8c7966','xtick.color':'#46372b','ytick.color':'#46372b','axes.unicode_minus':False})
def draw(lang):
    data=np.load(HERE/'review-fields.npz');j=json.loads((HERE/'verification.json').read_text())
    it=lang=='it'
    fig,(ax,bx)=plt.subplots(1,2,figsize=(10.7,3.55),gridspec_kw={'width_ratios':[2.05,1]})
    fig.subplots_adjust(left=.085,right=.97,bottom=.25,top=.75,wspace=.31)
    fig.patch.set_facecolor('#faf6ed')
    cmap=LinearSegmentedColormap.from_list('leaf',['#f6f1e7','#d6dec4','#a6c798','#5d946d','#2b604a','#193f33'])
    for a in (ax,bx):a.set_facecolor('#faf6ed');a.spines[['top','right']].set_visible(False)
    x=np.arange(51);z=np.arange(2.5,2400.,5.)
    xx,zz=np.meshgrid(x,z)
    field=data['vertical'].T
    im=ax.contourf(xx,zz,np.maximum(1e-12,field),levels=np.geomspace(1e-8,1e-4,61),cmap=cmap,norm=LogNorm(vmin=1e-8,vmax=1e-4),extend='max')
    ax.set_ylim(0,1250);ax.set_xlim(0,50);ax.set_xticks([0,5,20,30,50]);ax.set_xlabel('Distanza sottovento (km)' if it else 'Downwind distance (km)')
    ax.set_ylabel('Quota (m)' if it else 'Height (m)')
    cb=fig.colorbar(im,ax=ax,orientation='horizontal',ticks=[1e-8,1e-6,1e-4],pad=.38,fraction=.105,aspect=40)
    cb.set_label(r'$S=UC/Q\quad(\mathrm{m}^{-2})$',fontsize=9,labelpad=1)
    sizes=[v['transverse_cells'] for v in j['grids'].values()];errs=[100*v['max_L1_over_51_planes'] for v in j['grids'].values()]
    bx.loglog(sizes,errs,'o-',color='#417152',lw=1.8);bx.set_ylim(.065,2.4);bx.set_xticks(sizes,['16 800','67 200','268 800'])
    bx.set_yticks([.1,.4,1.6],[r'$0.1$',r'$0.4$',r'$1.6$']);bx.minorticks_off()
    bx.set_xlabel('Celle per sezione' if it else 'Cells per cross-section');bx.set_ylabel(r'Errore $L^1$ (\%)' if it else r'$L^1$ error (\%)')
    bx.grid(axis='y',color='#d9cdbd',lw=.6)
    fig.text(.085,.91,'Trasporto continuo su 50 km' if it else 'Continuous transport over 50 km',fontsize=18)
    fig.text(.085,.81,'Sezione verticale del tracciante su terreno piano' if it else 'Vertical tracer section over flat ground',fontsize=10)
    fig.text(.69,.81,'Verifica su tre maglie' if it else 'Verification on three grids',fontsize=10)
    for ext in ('png','pdf'):fig.savefig(HERE/f'distance-{lang}.{ext}',dpi=195,facecolor=fig.get_facecolor(),bbox_inches='tight',pad_inches=.15)
    plt.close(fig)
if __name__=='__main__':
    for lang in ('it','en'):draw(lang)
