"""Build the portable review scene from true OpenFOAM cell volumes, never from a surface."""
import math
import sys
from pathlib import Path
import bpy
from mathutils import Vector

here=Path(__file__).resolve().parent
bpy.ops.wm.read_factory_settings(use_empty=True)
sc=bpy.context.scene
sc.name='Thermal convection | air | 0–40 s'
sc.render.engine='CYCLES'
sc.cycles.samples=20
sc.cycles.use_denoising=True
sc.render.resolution_x=960;sc.render.resolution_y=720;sc.render.resolution_percentage=100
sc.world=bpy.data.worlds.new('Studio | open background')
sc.world.use_nodes=True
sc.world.node_tree.nodes.get('Background').inputs[0].default_value=(.035,.058,.068,1)
sc.world.node_tree.nodes.get('Background').inputs[1].default_value=.32

def mat(name,rgb,rough=.7):
    m=bpy.data.materials.new(name);m.diffuse_color=(*rgb,1);m.use_nodes=True
    nd=m.node_tree.nodes.get('Principled BSDF');nd.inputs['Base Color'].default_value=(*rgb,1);nd.inputs['Roughness'].default_value=rough
    return m

def plane(name,xy,size,z,material):
    bpy.ops.mesh.primitive_plane_add(size=1,location=(*xy,z));o=bpy.context.object;o.name=name
    o.scale=(size[0],size[1],1);o.data.materials.append(material)
def line(name,points,radius,m):
    cu=bpy.data.curves.new(name,'CURVE');cu.dimensions='3D';cu.bevel_depth=radius;cu.bevel_resolution=1
    s=cu.splines.new('POLY');s.points.add(len(points)-1)
    for p,co in zip(s.points,points):p.co=(*co,1)
    obj=bpy.data.objects.new(name,cu);sc.collection.objects.link(obj);cu.materials.append(m)
ground=mat('Matte neutral floor',(.028,.054,.062))
grid=mat('Metric grid',(.115,.19,.19))
edge=mat('Enclosure limits',(.17,.28,.28))
heated=mat('Heated floor faces',(.48,.16,.052))
plane('Floor • 10 × 10 m',(5,5),(10,10),-.015,ground)
plane('Constant temperature • 312 K • 2.5 × 2.5 m',(5,5),(2.5,2.5),-.006,heated)
for i in range(11):
    line('Floor grid X',[(i,0,-.008),(i,10,-.008)],.006,grid)
    line('Floor grid Y',[(0,i,-.008),(10,i,-.008)],.006,grid)
for x,y in [(0,10),(10,10),(0,0)]:
    line('Vertical scale 0–5 m',[(x,y,0),(x,y,5)],.009,edge)
    for z in range(1,6):line('Metre mark',[(x,y,z),(x+.16,y,z)],.009,edge)
line('Ceiling outline',[(0,0,5),(0,10,5),(10,10,5)],.009,edge)
volume=bpy.data.volumes.new('OpenFOAM • excess temperature [K]')
volume.filepath=str(here/'volume/thermal_0001.vdb')
volume.is_sequence=True;volume.frame_start=1;volume.frame_duration=20;volume.sequence_mode='CLIP'
o=bpy.data.objects.new('Solved temperature excess • volume',volume);sc.collection.objects.link(o)
o['display quantity']='(T − 300 K) / 12 K → optical density, dimensionless'
o['time mapping']='Frame 1 = 2 seconds, frame 20 = 40 seconds'
m=bpy.data.materials.new('Warm-air diagnostic • volumetric transfer');m.use_nodes=True;nt=m.node_tree;nt.nodes.clear()
out=nt.nodes.new('ShaderNodeOutputMaterial')
vol=nt.nodes.new('ShaderNodeVolumePrincipled');vol.inputs['Color'].default_value=(.99,.64,.34,1)
density=nt.nodes.new('ShaderNodeAttribute');density.attribute_name='density'
scale=nt.nodes.new('ShaderNodeMath');scale.operation='MULTIPLY';scale.inputs[1].default_value=11
nt.links.new(density.outputs['Fac'],scale.inputs[0]);nt.links.new(scale.outputs[0],vol.inputs['Density'])
# Clear the default density grid attribute: its value already enters explicitly above.
if 'Density Attribute' in vol.inputs:vol.inputs['Density Attribute'].default_value=''
# Warm anomaly in Kelvin drives the emission strength; the background stays transparent.
glow=nt.nodes.new('ShaderNodeMath');glow.operation='MULTIPLY';glow.inputs[1].default_value=2.2
nt.links.new(density.outputs['Fac'],glow.inputs[0]);nt.links.new(glow.outputs[0],vol.inputs['Emission Strength'])
vol.inputs['Emission Color'].default_value=(1.0,.38,.07,1)
vol.inputs['Anisotropy'].default_value=.06
nt.links.new(vol.outputs['Volume'],out.inputs['Volume']);volume.materials.append(m)
for name,co,energy,size in [('Large softbox',(1,2,10),670,7),('Rim',(8,9,7),1040,4)]:
    l=bpy.data.lights.new(name,'AREA');l.energy=energy;l.shape='DISK';l.size=size
    o=bpy.data.objects.new(name,l);sc.collection.objects.link(o);o.location=co
    o.rotation_euler=(Vector((5,5,1.3))-o.location).to_track_quat('-Z','Y').to_euler()
cam=bpy.data.cameras.new('Review camera');obj=bpy.data.objects.new('Review camera',cam);sc.collection.objects.link(obj)
obj.location=(15,-10,8.0);target=Vector((5,5,1.7));obj.rotation_euler=(target-obj.location).to_track_quat('-Z','Y').to_euler();cam.type='ORTHO';cam.ortho_scale=14.0;sc.camera=obj
sc.frame_start=1;sc.frame_end=20;sc.render.fps=4;sc.frame_set(20)
sc.render.image_settings.file_format='PNG';sc.render.filepath='//frames/thermal_'
for screen in bpy.data.screens:
    for area in screen.areas:
        if area.type=='VIEW_3D':
            area.spaces.active.region_3d.view_perspective='CAMERA'
            area.spaces.active.shading.type='MATERIAL'
sc['Scientific scope']='Independent hot-room demonstration. No stack, material release or pollutant.'
sc['Display']='Optical density is a transfer function for a temperature difference. Air density is not rendered.'
bpy.context.preferences.filepaths.save_version=0
bpy.ops.wm.save_as_mainfile(filepath=str(here/'Convezione_termica.blend'),relative_remap=True)
volume.filepath='//volume/thermal_0001.vdb'
bpy.ops.wm.save_as_mainfile(filepath=str(here/'Convezione_termica.blend'))
if '--render' in sys.argv:
    (here/'frames').mkdir(exist_ok=True)
    sc.render.filepath=str(here/'frames/thermal_');bpy.ops.render.render(animation=True)
