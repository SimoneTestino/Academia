"""Centre-plane comparison and time series with one common absolute thermal scale."""
from pathlib import Path
import json
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
from matplotlib.animation import FFMpegWriter
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from volume import field

def sections(name, count, h):
    base = HERE/'cases'/name
    c = field(base/'0/C',count,3)
    ix,iy,iz = np.rint((c - [0,-3,0])/h-.5).astype(int).T
    # y=0 lies halfway between two rows. Average the two adjacent fluid values.
    pick = abs(c[:,1]) < h*.51
    nx,nz = round(18/h),round(6/h)
    coverage = np.zeros((nz,nx))
    np.add.at(coverage,(iz[pick],ix[pick]),1)
    result = []
    for t in range(3,31,3):
        value = field(base/str(t)/'T',count,1)[pick] - 300
        g = np.zeros_like(coverage)
        np.add.at(g,(iz[pick],ix[pick]),value)
        result.append(np.divide(g,coverage,where=coverage>0,out=np.full_like(g,np.nan)))
    return result

def render(animate=False):
    data = json.loads((HERE/'checks.json').read_text())
    fine = [c for c in data['cases'] if c['name'].startswith('fine-')]
    fields = [sections(c['name'],c['cells'],c['cell_m']) for c in fine]
    fig = plt.figure(figsize=(10.8,7.8), facecolor='#faf7f0')
    ax1,ax2 = fig.subplots(2,1,sharex=True)
    fig.subplots_adjust(left=.085,right=.835,top=.81,bottom=.15,hspace=.38)
    fig.text(.085,.933,'Il getto d’aria calda nel vento trasversale',fontsize=23,weight='semibold',color='#182d32')
    subtitle = fig.text(.085,.881,'',fontsize=11,color='#41575a')
    cmap = LinearSegmentedColormap.from_list('warm air',['#152e3b','#31798a','#99c3b0','#efd38e','#e69540','#ad4726'])
    cmap.set_bad('#596c72')
    titles = ['Galleggiamento termico attivo','Temperatura passiva, identico getto verticale']
    objects = []
    for ax,title,values in zip((ax1,ax2),titles,fields):
        image = ax.imshow(values[-1],origin='lower',extent=(0,18,0,6),norm=Normalize(0,12),cmap=cmap,aspect='auto',interpolation='nearest')
        ax.set_title(title,loc='left',size=12,fontweight='semibold',color='#182d32',pad=7)
        ax.add_patch(Rectangle((4.8,0),.6,1.8,color='#596c72',linewidth=0))
        ax.set_ylabel('Quota (m)')
        ax.set_yticks([0,2,4,6])
        ax.spines[['top','right']].set_visible(False)
        midline, = ax.plot([],[],color='white',linewidth=1.1,marker='o',ms=4,markerfacecolor='none')
        objects.append((image,midline))
    ax2.set_xlabel('Coordinata longitudinale x (m)  ·  bocca del condotto a x = 5,1 m')
    ax2.set_xticks(np.arange(0,19,3))
    cb=fig.colorbar(objects[0][0],cax=fig.add_axes([.866,.25,.018,.46]),ticks=[0,3,6,9,12])
    cb.set_label('Eccesso di temperatura (K)',size=10)
    fig.text(.085,.046,'Colore: sezione centrale y = 0 m.   ○  Baricentro di ΔT su quattro intere sezioni trasversali.',fontsize=10,color='#41575a')
    def frame(i):
        subtitle.set_text(f'Banco numerico OpenFOAM   ·   t = {3*(i+1):02d} s   ·   griglia 0,15 m   ·   vento 0,7 m/s   ·   bocca 312 K, ambiente 300 K')
        for (im,line),values,c in zip(objects,fields,fine):
            im.set_data(values[i])
            points = [s for s in c['series'][i]['sections'] if s['mean_z_weighted_by_deltaT_m'] is not None and s['max_deltaT_K']>.05]
            line.set_data([s['x_m'] for s in points],[s['mean_z_weighted_by_deltaT_m'] for s in points])
    frame(9)
    fig.savefig(HERE/'confronto-getto.png',dpi=145)
    if animate:
        writer=FFMpegWriter(fps=2,codec='libx264',extra_args=['-pix_fmt','yuv420p','-movflags','+faststart'])
        with writer.saving(fig,str(HERE/'confronto-getto.mp4'),100):
            for i in range(10):
                frame(i);writer.grab_frame()
    plt.close(fig)

if __name__=='__main__':
    render('--video' in sys.argv)
