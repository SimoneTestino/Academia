"""Sample the extended OpenFOAM potential-flow solution for a perspective illustration.

Every streamline is integrated in both directions inside the solved 3D grid.
Projection selects the curves that cross the image. XY coordinates are metres
relative to the reported EPSG:32632 origin. Z is absolute EGM2008 orthometric
height in metres. The fourth value is speed in m/s. Regenerate the input
with the parent basin_flow/run.sh; point --case to that case directory.
"""
from argparse import ArgumentParser
import hashlib
import json
from pathlib import Path
import sys
import numpy as np

def prepare(basin, case, output):
    sys.path.insert(0,str(basin))
    from view import native_field
    height, velocity, raw = native_field(case)
    velocity_hash=hashlib.sha256(raw).hexdigest()
    reference=json.loads((basin/"verification.json").read_text())
    if velocity_hash!=reference["velocity_sha256"]:
        raise ValueError("The native OpenFOAM field differs from the checked basin edition")
    origin=np.array([445000.,4910000.,0.])
    target=np.array([-6.,7.,.5])
    bearing,depression=100.,18.
    az,el=np.deg2rad([bearing,depression])
    forward=np.array([np.sin(az)*np.cos(el),np.cos(az)*np.cos(el),-np.sin(el)])
    right=np.cross(forward,[0.,0.,1.]);right/=np.linalg.norm(right)
    up=np.cross(right,forward)
    distance,width,aspect=28.,13.,1.2
    eye=target-distance*forward
    def uv(points):
        v=(points-origin)/1000-eye
        return np.column_stack((v@right,v@up*aspect))*(distance/width)/(v@forward)[:,None]+.5
    def in_frame(projected,margin=0):
        return np.all((projected>=-margin)&(projected<=1+margin),axis=1)
    tracks=[]
    # Intersect screen rays with a surface 320 m above real gridded terrain.
    # This gives the foreground, ridges and coastal water comparable visual spacing.
    for i,y in enumerate(np.linspace(-.11,1.08,13)):
        ray=forward+up*(y-.5)*(width/distance)/aspect
        z=.6
        for _ in range(14):
            pt=(eye+ray*((z-eye[2])/ray[2]))*1000+origin
            z=(float(height(pt[[1,0]][None,:])[0])+320)/1000
        start=pt.copy()
        halves=[]
        for sign in (-1,1):
            segment=[]
            point=start.copy()
            for _ in range(620):
                v=velocity(point[None,:])[0]
                if not np.all(np.isfinite(v)) or np.linalg.norm(v)<.2:break
                dt=sign*200/np.linalg.norm(v)
                midpoint=point+v*dt/2
                vm=velocity(midpoint[None,:])[0]
                if not np.all(np.isfinite(vm)):break
                next_point=point+vm*dt
                if not np.all(np.isfinite(velocity(next_point[None,:]))):break
                segment.append(next_point);point=next_point
                if len(segment)>5 and not in_frame(uv(point[None,:]),.07)[0]:break
            halves.append(segment)
        points=np.array(halves[0][::-1]+[start]+halves[1])
        projected=uv(points)
        if not in_frame(projected).any() or in_frame(projected[[0,-1]],.04).any():continue
        samples=np.round(np.column_stack((points-origin,np.linalg.norm(velocity(points),axis=1))),3)
        ends=uv(samples[[0,-1],:3]+origin)
        tracks.append({"id":i,"endpoints_uv":ends.round(6).tolist(),"points_m_and_speed":samples.tolist()})
    if len(tracks)<8:raise ValueError("Too few complete crossings of the final crop")
    doc={"case":"basin-potential-20220110T1600Z","velocity_sha256":velocity_hash,"integrator":"midpoint RK2",
         "integration_step_m":200,"seed_height_agl_m":320,"uv_aspect_ratio":aspect,
         "region_origin_epsg32632_m":origin[:2].tolist(),"scene_origin_epsg32632_m":origin[:2].tolist(),
         "target_scene_km":target.tolist(),"eye_scene_km":eye.tolist(),"camera_width_at_target_km":width,
         "camera_distance_km":distance,"camera_bearing_deg":bearing,"camera_depression_deg":depression,
         "selected_tracks":tracks}
    output.write_text(json.dumps(doc,separators=(",",":"),allow_nan=False)+"\n")
    print(len(tracks),"crossings of the oblique coastal frame",velocity_hash)

if __name__=="__main__":
    root=Path(__file__).resolve().parent
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--basin",type=Path,default=root.parent)
    parser.add_argument("--case",type=Path)
    parser.add_argument("--output",type=Path,default=root/"cover-streamlines.json")
    args=parser.parse_args()
    prepare(args.basin,args.case or args.basin/"native",args.output)
