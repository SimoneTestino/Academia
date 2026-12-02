"""Combine the independent Blender render with an OpenFOAM cell-centred section."""
from pathlib import Path
import json
import subprocess
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, PowerNorm
from volume import field

HERE=Path(__file__).resolve().parent
FIG=HERE/'figures'
PALETTE=LinearSegmentedColormap.from_list('thermal',['#f6f7ee','#d7ecd2','#87c9b0','#338e86','#245867','#d96528','#f4be56'])
TEXT={'it':('Convezione dell’aria','Volume di temperatura','Sezione verticale','Quota (m)','Temperatura sopra il fondo di 300 K (K)','OpenFOAM v2512  /  131.072 celle  /  pavimento riscaldato a 312 K','Prova in cavità chiusa. Il colore rende visibile il riscaldamento dell’aria.'),
      'en':('Air convection','Volumetric temperature field','Vertical section','Height (m)','Temperature above the 300 K baseline (K)','OpenFOAM v2512  /  131,072 cells  /  floor patch at 312 K','Closed-cavity test. The colour makes the air temperature rise visible.')}
def main():
    FIG.mkdir(exist_ok=True)
    case=HERE/'runs/cavity64'; rep=json.loads((HERE/'checks/checks-64.json').read_bytes())
    n=64; count=rep['cells'];dx=10/n
    centres=field(case/'0/C',count,3);indices=np.rint(centres/dx-.5).astype(int); ix,iy,iz=indices.T
    z,x=np.mgrid[0:32,0:64]
    xx=(x+.5)*dx; zz=(z+.5)*dx
    for lang,t in TEXT.items():
        dest=FIG/lang;dest.mkdir(exist_ok=True)
        for i,rec in enumerate(rep['series'],1):
            sec=rec['time_s'];T=field(case/str(sec)/'T',count,1)-300
            U=field(case/str(sec)/'U',count,3)
            # Average the two central planes on either side of the cavity symmetry plane.
            Q=[]
            for var in (T,U[:,0],U[:,1]):
                plane=np.zeros((32,64));mask=(iz==31)|(iz==32)
                np.add.at(plane,(iy[mask],ix[mask]),var[mask]/2)
                Q.append(plane)
            f=plt.figure(figsize=(13.2,7.42),dpi=100,facecolor='#f6f7f1')
            f.text(.042,.91,t[0],fontsize=29,weight='medium',color='#173d3a')
            f.text(.043,.863,t[5],fontsize=11,color='#405c59')
            f.text(.95,.912,f'{sec:02d} s',fontsize=23,ha='right',color='#175c52')
            f.text(.043,.791,t[1],fontsize=13,weight='bold',color='#173d3a')
            f.text(.551,.791,t[2]+'   ·   y = 5 m',fontsize=13,weight='bold',color='#173d3a')
            a=f.add_axes([.042,.206,.465,.556]);a.imshow(Image.open(HERE/'frames'/f'thermal_{i:04d}.png'));a.set_axis_off()
            b=f.add_axes([.558,.425,.39,.302])
            q=b.pcolormesh(np.linspace(0,10,65),np.linspace(0,5,33),Q[0],shading='flat',cmap=PALETTE,norm=PowerNorm(.55,vmin=0,vmax=2))
            b.set(aspect='equal',xlim=(0,10),ylim=(0,5),xlabel='x (m)',ylabel=t[3])
            b.tick_params(labelsize=8);b.spines[['top','right']].set_visible(False)
            sy,sx=slice(1,None,3),slice(1,None,3)
            vx,vy=Q[1][sy,sx],Q[2][sy,sx]
            visible=np.hypot(vx,vy)>.002;xxq,zzq=xx[sy,sx],zz[sy,sx]
            if np.any(visible):
                v=b.quiver(xxq[visible],zzq[visible],vx[visible],vy[visible],angles='xy',scale_units='xy',scale=.095,color='#273d3d',width=.0036)
                b.quiverkey(v,.81,.94,.05,'0.05 m/s',labelpos='W',coordinates='axes',fontproperties={'size':8})
            c=f.add_axes([.565,.272,.375,.017]);cb=f.colorbar(q,cax=c,orientation='horizontal',ticks=[0,.1,.25,.5,1,1.5,2])
            cb.ax.tick_params(labelsize=8);cb.set_label(t[4],fontsize=9)
            f.text(.044,.094,t[6],fontsize=11,color='#304e4b')
            f.savefig(dest/f'frame-{i:04d}.png',dpi=100);plt.close(f)
        im=Image.open(dest/'frame-0020.png');im.save(FIG/f'convection-{lang}.png',optimize=True)
        subprocess.run(['ffmpeg','-hide_banner','-loglevel','error','-y','-framerate','3','-i',str(dest/'frame-%04d.png'),'-c:v','libx264','-preset','medium','-crf','19','-pix_fmt','yuv420p','-movflags','+faststart',str(FIG/f'convection-{lang}.mp4')],check=True)
if __name__=='__main__':main()
