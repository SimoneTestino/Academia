"""Render bilingual figures using only QC-selected observations from the two release windows."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from typing import NamedTuple


class Labels(NamedTuple):
    title: str
    description: str
    morning: str
    afternoon: str
    altitude: str
    east: str
    north: str
    vertical: str
    temperature: str
    median: str
    wind_time: str
    wind_note: str
    credit: str
    gradient_title: str
    gradient_subtitle: str
    gradient_unit: str
    local_time: str
    gradient_method: str
    gradient_limit: str


LANG = {
'it': Labels('Profili osservati a Bolzano','14 febbraio 2017 · ore locali CET (UTC+1) · due postazioni distanti 1,46 km','Mattino','Pomeriggio','Quota (m s.l.m.)','Est','Nord','Verticale','Temperatura','Mediana','Fine media SODAR','SODAR al tetto: medie di 30 min, classi 10/11 per componente. MTP all’aeroporto: temperatura ogni 10 min, livelli a passo 50 m.','Dati: Falocchi et al. (2019), PANGAEA 898758 (vento) e 898759 (temperatura). Elaborazione locale, temperatura CC BY-NC 4.0.','Stratificazione termica osservata','Gradiente medio tra 250 e 350 m s.l.m. nei profili radiometrici dell’aeroporto · 14 febbraio 2017','dT/dz (K/km)','Ora locale CET (UTC+1)','Ogni punto è la differenza tra due temperature recuperate dal radiometro, divisa per 100 m.','La pressione in quota manca. Gli errori delle temperature alle due quote possono essere correlati.'),
'en': Labels('Observed profiles at Bolzano','14 February 2017 · local time CET (UTC+1) · two instruments 1.46 km apart','Morning','Afternoon','Elevation (m a.s.l.)','East','North','Vertical','Temperature','Median','SODAR averaging end','Rooftop SODAR: 30-minute means, quality classes 10/11 per component. Airport MTP: temperature every 10 min, 50 m output spacing.','Data: Falocchi et al. (2019), PANGAEA 898758 (wind) and 898759 (temperature). Local analysis, temperature CC BY-NC 4.0.','Observed thermal stratification','Layer-average gradient from 250 to 350 m a.s.l. in the airport radiometer profiles · 14 February 2017','dT/dz (K/km)','Local time CET (UTC+1)','Each point is the difference between two radiometer retrievals divided by their 100 m separation.','Without vertically resolved pressure, this gradient describes air temperature. Errors at the two retrieval heights may be correlated.')}
COLORS=['#004f61','#d66628','#7062a0','#768320']
INK='#22292c'

def groups(path, phase, key, time):
    out=defaultdict(list)
    with path.open() as f:
        for r in csv.DictReader(f):
            if r['window']==phase and int(r[key])>0: out[r[time][11:16]].append(r)
    return dict(sorted(out.items()))

def style(ax):
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(labelsize=8, length=3)
    ax.grid(axis='y',color='#d9ddda',linewidth=.6)
    ax.set_axisbelow(True)

def save(fig,path):
    fig.savefig(path.with_suffix('.png'),dpi=160,facecolor='white')
    fig.savefig(path.with_suffix('.pdf'),metadata={'CreationDate':None,'ModDate':None,'Creator':'Matplotlib','Author':'ColivingLiguria; observations by Falocchi et al.'},facecolor='white')
    plt.close(fig)

def draw(folder,lang):
    labels=LANG[lang]
    fig,axes=plt.subplots(2,4,figsize=(11.6,7.9),gridspec_kw={'width_ratios':[1,1,1,1.3]})
    fig.subplots_adjust(left=.075,right=.98,bottom=.138,top=.81,hspace=.78,wspace=.50)
    fig.text(.073,.964,labels.title,fontsize=21,weight='bold',color=INK)
    fig.text(.074,.924,labels.description,fontsize=10,color='#41494b')
    strat,grad_ax=plt.subplots(1,2,figsize=(9,4.7),sharey=True)
    strat.subplots_adjust(left=.085,right=.97,top=.72,bottom=.32,wspace=.18)
    strat.text(.083,.925,labels.gradient_title,fontsize=19,weight='bold',color=INK)
    strat.text(.083,.855,labels.gradient_subtitle,fontsize=10,color='#41494b')
    for idx,phase in enumerate(('AM','PM')):
        wind=groups(folder/'sodar_observed.private.csv',phase,'release_overlap_min','end_CET')
        thermal=groups(folder/'mtp_observed.private.csv',phase,'during_release','timestamp_CET')
        window=['07:00–08:00','12:45–14:15'][idx]
        row=axes[idx]
        y=row[0].get_position().y1+.063
        fig.text(.075,y,(labels.morning if idx == 0 else labels.afternoon)+'   '+window,fontsize=13.2,weight='bold')
        for col,comp in enumerate('UVW'):
            ax=row[col]
            for i,(time,points) in enumerate(wind.items()):
                z=[int(r['z_ASL_m']) for r in points]
                u=[float(r[comp+'_m_s']) if r[comp+'_m_s'] else np.nan for r in points]
                ax.plot(u,z,marker='.',markersize=3,linewidth=1.1,color=COLORS[i],label=time)
            bound=[2.5,7.6,1.9][col]
            all_observed=[float(r[comp+'_m_s']) for rset in wind.values() for r in rset if r[comp+'_m_s']]
            # Complete campaign scale, including the strongest observed component in either window.
            assert max(abs(v) for v in all_observed)<=bound, (comp,min(all_observed),max(all_observed),bound)
            ax.set_xlim(-bound,bound);ax.axvline(0,color='#b5b9b5',linewidth=.65,zorder=0)
            ax.set_ylim(299,701);ax.set_yticks([315,415,515,615,685])
            if not col:ax.set_ylabel(labels.altitude,fontsize=9)
            else:ax.tick_params(labelleft=False)
            ax.set_title((labels.east, labels.north, labels.vertical)[col]+' '+comp+' (m/s)',fontsize=10,loc='left',pad=5);style(ax)
        handles,wind_labels=row[0].get_legend_handles_labels()
        fig.legend(handles,wind_labels,loc='lower left',bbox_to_anchor=(.51,y-.011),ncol=4,frameon=False,fontsize=8,handlelength=1.8,borderpad=0,columnspacing=.8)
        fig.text(.40,y+.003,labels.wind_time,fontsize=8,ha='center')
        ax=row[3]
        profiles=[]
        ts=[]
        gr=[]
        for time,points in thermal.items():
            zz=np.array([int(r['z_ASL_m']) for r in points])
            tt=np.array([float(r['T_observed_C']) if r['T_observed_C'] else np.nan for r in points])
            ax.plot(tt,zz,linewidth=.7,color='#adb2b4',alpha=.9)
            profiles.append(tt)
            ts.append(time)
            gr.append(round(float((tt[zz==350][0]-tt[zz==250][0])*10),3))
        ax.plot(np.nanmedian(profiles,axis=0),zz,color='#006b62',linewidth=2,label=labels.median+f' (n={len(profiles)})')
        ax.set_xlim(-2,12);ax.set_ylim(230,1280);ax.set_yticks([250,500,750,1000,1250])
        assert np.nanmin(profiles)>=-2 and np.nanmax(profiles)<=12
        ax.set_title(labels.temperature+' (°C)',fontsize=10,loc='left',pad=5);ax.set_ylabel(labels.altitude,fontsize=9);ax.legend(loc='lower left',frameon=False,fontsize=7.6,handlelength=1.6);style(ax)
        ax=grad_ax[idx];style(ax)
        ax.plot(range(len(gr)),gr,color=COLORS[idx],marker='o',ms=4,lw=1)
        ax.axhline(np.median(gr),color=COLORS[idx],linewidth=1.1,ls='--',label=labels.median+' = '+(f'{np.median(gr):.1f}'.replace('.',',') if lang=='it' else f'{np.median(gr):.1f}')+' K/km')
        ax.set_xticks(range(len(ts)),ts,rotation=35,ha='right');ax.set_title((labels.morning if idx == 0 else labels.afternoon)+'   '+window,fontsize=11.5,loc='left',weight='bold')
        ax.set_ylim(-10.5,0);ax.set_ylabel(labels.gradient_unit if not idx else '');ax.legend(fontsize=8,frameon=False,loc='upper right')
        ax.set_xlabel(labels.local_time,fontsize=9)
    fig.text(.075,.070,labels.wind_note,fontsize=8.5)
    fig.text(.075,.037,labels.credit,fontsize=8)
    save(fig,folder/f'observed-profiles-{lang}')
    strat.text(.085,.126,labels.gradient_method,fontsize=8.5)
    strat.text(.085,.083,labels.gradient_limit,fontsize=8.5)
    strat.text(.085,.028,labels.credit,fontsize=8)
    save(strat,folder/f'thermal-gradient-{lang}')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('destination',type=Path)
    folder=p.parse_args().destination
    for lang in LANG:draw(folder,lang)
