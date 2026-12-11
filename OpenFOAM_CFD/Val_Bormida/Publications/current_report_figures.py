"""Generate the two LaTeX vector plates from the published wind and thermal results."""
import argparse
import json
from pathlib import Path

import numpy as np
from shapely import Polygon, union_all


def wind_plate(data):
    score = json.loads(data.read_bytes())
    output = [r'\begin{tikzpicture}[x=1.63cm,y=.94cm, every node/.style={font=\footnotesize}]']
    for speed in [0,1,2,3,4]:
        output.append(rf'\draw[EEInk!23,line width=.25pt] (.65,{speed})--(5.35,{speed});'
                      rf'\node[left] at (.65,{speed}) {{{speed}}};')
    for day, cohort in score['primary_CET_start_by_UTC_date'].items():
        if not cohort['hours']:
            continue
        x = int(day[-2:])-4
        stats = cohort['methods']['valley_CFD_response']
        a, b = stats['observed_mean_m_s'], stats['model_mean_m_s']
        output.extend([
          rf'\node[below] at ({x},0) {{{x+4} ({cohort["hours"]})}};',
          rf'\draw[EEInk!55,thin] ({x-.09:.2f},{a})--({x+.09:.2f},{b});',
          rf'\fill[EEInk] ({x-.09:.2f},{a}) circle (2.1pt);',
          rf'\node[diamond,fill=blue!35!EEInk,inner sep=1.9pt] at ({x+.09:.2f},{b}) {{}};'])
    output.extend([r'\node[anchor=south west] at (.65,4.14) {$U\ (\mathrm{m\,s^{-1}})$};',
      r'\fill[EEInk] (2.06,4.35) circle (2.1pt); \node[right] at (2.11,4.35) {\Bilingual{Osservata}{Observed}};',
      r'\node[diamond,fill=blue!35!EEInk,inner sep=1.9pt] at (3.65,4.35) {}; \node[right] at (3.70,4.35) {\Bilingual{Ricostruita}{Reconstructed}};',
      r'\node[below] at (3,-.55) {\Bilingual{Giorno di dicembre 2026 (ore abbinate)}{December 2026 day (paired hours)}};',r'\end{tikzpicture}'])
    return '\n'.join(output)+'\n'


def thermal_plate(data):
    field = json.loads(data.read_bytes())
    geometry = field['geometry']
    output = [r'\begin{tikzpicture}[x=.059cm,y=.059cm,every node/.style={font=\footnotesize}]']
    for tick in [0,20,40,60,80]:
        output.append(rf'\draw[EEInk!20,line width=.25pt] (-142,{tick})--(55,{tick}); \node[left] at (-142,{tick}) {{{tick}}};')
    for tick in [-120,-80,-40,0,40]:
        output.append(rf'\node[below] at ({tick},-2) {{{tick}}};')
    for left,right,_,_,roof in geometry['halls_m']:
        output.append(rf'\path[fill=EEInk!3!BormidaReaderPaper,draw=EEInk!32,line width=.35pt] ({left},0) rectangle ({right},{roof});')
    radius=geometry['radius_m']
    output.append(rf'\path[fill=EEInk!62] ({-radius:.2f},0) rectangle ({radius:.2f},{geometry["height_m"]});')
    for shell,colour in zip(field['shells'],['orange!38!yellow!50!white','orange!65!brown','red!42!brown']):
        pts=np.asarray(shell['vertices_dm'],dtype=float).reshape(-1,3)/10
        tri=np.asarray(shell['triangles']).reshape(-1,3)
        flat=pts[:,[0,2]]
        polys=[Polygon(t) for t in flat[tri] if not np.all(t[0]==t[1])]
        shape=union_all([p for p in polys if p.area>0]).simplify(.05,preserve_topology=True)
        for part in getattr(shape,'geoms',[shape]):
            if part.geom_type!='Polygon':
                continue
            rings=[part.exterior,*part.interiors]
            paths=[' -- '.join(f'({x:.2f},{z:.2f})' for x,z in ring.coords)+' -- cycle' for ring in rings]
            output.append(r'\path[fill='+colour+r',even odd rule] '+' '.join(paths)+';')
    output.extend([r'\node[above right] at (-142,83) {$z\ (\mathrm{m})$};',
       r'\draw[->,EEInk,thick] (-127,63)--(-107,63);\node[above] at (-117,64) {$3\ \mathrm{m\,s^{-1}}$};',
       r'\node[below] at (-40,-10) {$x\ (\mathrm{m})$};',
       r'\node[anchor=west] at (-85,88) {$T$};'])
    for x,t,c in [(-73,16,'orange!38!yellow!50!white'),(-44,30,'orange!65!brown'),(-15,70,'red!42!brown')]:
        output.append(rf'\fill[{c}] ({x},86) rectangle ({x+3},90); \node[anchor=west] at ({x+3},88) {{{t}\,°C}};')
    return '\n'.join([*output,r'\end{tikzpicture}'])+'\n'


if __name__=='__main__':
    args=argparse.ArgumentParser(description=__doc__)
    for name in ('wind','stack','output'):
        args.add_argument(name,type=Path)
    p=args.parse_args()
    p.output.mkdir(parents=True,exist_ok=True)
    (p.output/'december-wind.tex').write_text(wind_plate(p.wind))
    (p.output/'industrial-plume.tex').write_text(thermal_plate(p.stack))
