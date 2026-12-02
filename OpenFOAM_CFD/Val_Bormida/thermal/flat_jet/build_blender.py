"""Generate two synchronised Blender review scenes from the audited OpenVDB sequences."""
import sys
from pathlib import Path
import bpy
from mathutils import Vector

BASE = Path(__file__).resolve().parent
bpy.ops.wm.read_factory_settings(use_empty=True)
first = bpy.context.scene
first.name = '01 · Air jet with buoyancy'
first.render.engine = 'CYCLES'
first.cycles.samples = 20
first.cycles.use_denoising = True
first.render.resolution_x = 1100
first.render.resolution_y = 600
first.render.resolution_percentage = 100
first.world = bpy.data.worlds.new('Studio | seawater grey')
first.world.use_nodes = True
world = first.world.node_tree.nodes.get('Background')
world.inputs[0].default_value = (.085, .11, .13, 1)
world.inputs[1].default_value = .43

def paint(name, rgb, roughness):
    mat = bpy.data.materials.new(name)
    mat.diffuse_color = (*rgb, 1)
    mat.use_nodes = True
    shader = mat.node_tree.nodes.get('Principled BSDF')
    shader.inputs['Base Color'].default_value = (*rgb, 1)
    shader.inputs['Roughness'].default_value = roughness
    return mat

def box(name, centre, dimensions, material):
    bpy.ops.mesh.primitive_cube_add(size=1, location=centre)
    obj = bpy.context.object
    obj.name = name
    obj.dimensions = dimensions
    obj.data.materials.append(material)
    return obj

floor = paint('Slate floor', (.07, .11, .13), .78)
metal = paint('Test duct', (.24, .33, .36), .5)
rim = paint('Mouth', (.57, .25, .085), .47)
mark = paint('Metric scale', (.27, .33, .32), .8)
box('Test section 18 × 6 m', (9,0,-.045), (18, 6, .08), floor)
box('Square duct 0.6 × 0.6 × 1.8 m', (5.1,0,.9), (.6,.6,1.8), metal)
box('Inlet plane 312 K', (5.1,0,1.8), (.599,.599,.01), rim)
for x in range(19):
    box(f'x = {x} m', (x,-2.86,-.001), (.018,.27 if x % 3 == 0 else .13,.01), mark)
for x in (7.5,10.5,13.5,16.5):
    box(f'Sampling plane x = {x} m | floor mark', (x,0,-.002), (.014,6,.01), mark)
for name, pos, energy, size in [('Key', (4,-3,9), 1050, 7), ('Fill', (14,6,9), 1600, 8)]:
    lt = bpy.data.lights.new(name, 'AREA')
    lt.energy = energy
    lt.size = size
    obj = bpy.data.objects.new(name, lt)
    first.collection.objects.link(obj)
    obj.location = pos
    obj.rotation_euler = (Vector((9,0,1.7)) - obj.location).to_track_quat('-Z','Y').to_euler()
camera = bpy.data.cameras.new('Oblique section')
obj = bpy.data.objects.new('Review camera', camera)
first.collection.objects.link(obj)
obj.location = (12,-21,9.5)
target = Vector((9,0,2.4))
obj.rotation_euler = (target - obj.location).to_track_quat('-Z','Y').to_euler()
camera.type = 'ORTHO'
camera.ortho_scale = 19.8
first.camera = obj
first.frame_start, first.frame_end, first.render.fps = 1, 10, 3

# Copy the fixed observation geometry so both scenes keep the same framing and scale.
gas_mode = '--gas' in sys.argv
if gas_mode:
    experiments = [('Wind 0.7 · 312 K','W07-T312'), ('Wind 0.4 · 312 K','W04-T312'),
                   ('Wind 1.2 · 312 K','W12-T312'), ('Wind 0.7 · 300 K','W07-T300')]
    variants = [(label+' · '+var, 'gas-vdb/'+folder, key) for label,folder in experiments
                for var,key in [('Gas','marker'), ('Heat','thermal_fraction')]]
    file_name='Banco_gas_vento.blend'
else:
    variants = [('Air jet with buoyancy','vdb/active','density'),
                ('Air jet with passive temperature','vdb/passive','density')]
    file_name='Getto_termico.blend'
scenes = [first] + [first.copy() for variant in variants[1:]]
material = bpy.data.materials.new('Excess temperature | common transfer')
material.use_nodes = True
nodes = material.node_tree.nodes
links = material.node_tree.links
nodes.clear()
out = nodes.new('ShaderNodeOutputMaterial')
volume = nodes.new('ShaderNodeVolumePrincipled')
volume.inputs['Color'].default_value = (.98,.65,.31,1)
if 'Density Attribute' in volume.inputs:
    volume.inputs['Density Attribute'].default_value = ''
attribute = nodes.new('ShaderNodeAttribute')
attribute.attribute_name = 'density'
ramp = nodes.new('ShaderNodeValToRGB')
ramp.color_ramp.elements[0].color = (.10,.43,.58,1)
ramp.color_ramp.elements[1].color = (1,.31,.06,1)
ramp.color_ramp.elements.new(.19).color = (.27,.64,.65,1)
ramp.color_ramp.elements.new(.5).color = (.99,.70,.28,1)
links.new(attribute.outputs['Fac'], ramp.inputs[0])
links.new(ramp.outputs[0], volume.inputs['Color'])
links.new(ramp.outputs[0], volume.inputs['Emission Color'])
for socket, factor in [('Density',1.15),('Emission Strength',.80)]:
    mult = nodes.new('ShaderNodeMath')
    mult.operation = 'MULTIPLY'
    mult.inputs[1].default_value = factor
    links.new(attribute.outputs['Fac'], mult.inputs[0])
    links.new(mult.outputs[0], volume.inputs[socket])
volume.inputs['Emission Color'].default_value = (1,.45,.16,1)
links.new(volume.outputs['Volume'],out.inputs['Volume'])
for index,(scene,(name,folder,attr)) in enumerate(zip(scenes,variants),1):
    scene.name = f'{index:02} · {name}'
    scene.use_fake_user = True
    grid = bpy.data.volumes.new(name)
    grid.filepath = str(BASE / folder / 'jet_0001.vdb')
    grid.is_sequence = True
    grid.frame_duration = 10
    grid.frame_start = 1
    grid.sequence_mode = 'CLIP'
    gas = bpy.data.objects.new('OpenFOAM · '+attr,grid)
    scene.collection.objects.link(gas)
    this_material = material.copy()
    this_material.name = name + ' · transfer'
    attr_node = next(n for n in this_material.node_tree.nodes if n.type=='ATTRIBUTE')
    attr_node.attribute_name=attr
    # Gas and heat use an equal zero-anchored opacity scale. Give gas a cool hue.
    if attr=='marker':
        colors = next(n for n in this_material.node_tree.nodes if n.type=='VALTORGB').color_ramp.elements
        for e,c in zip(colors,[(.06,.14,.37,1),(.12,.44,.69,1),(.35,.8,.86,1),(.79,.94,.98,1)]):e.color=c
    grid.materials.append(this_material)
    scene['Physical quantity'] = 'C/C0, dilute gas marker' if attr=='marker' else '(T − 300 K)/12 K, thermal anomaly.'
    scene['Time'] = 'Frame 1 = 3 s. Frame 10 = 30 s; metric model units.'
    scene.frame_set(10)
for screen in bpy.data.screens:
    for area in screen.areas:
        if area.type == 'VIEW_3D':
            view = area.spaces.active
            view.region_3d.view_rotation = obj.rotation_euler.to_quaternion()
            view.region_3d.view_location = target
            view.region_3d.view_distance = 17
            view.region_3d.view_perspective = 'ORTHO'
            view.overlay.show_overlays = False
            view.shading.type = 'MATERIAL'
bpy.context.preferences.filepaths.save_version = 0
bpy.ops.wm.save_as_mainfile(filepath=str(BASE/file_name),compress=True,relative_remap=True)
for name,folder,_ in variants:
    bpy.data.volumes[name].filepath = '//'+folder+'/jet_0001.vdb'
bpy.ops.wm.save_as_mainfile(filepath=str(BASE/file_name),compress=True)
if not gas_mode and '--animation' in sys.argv:
    for scene,mode in zip(scenes,['active','passive']):
        outdir = BASE/'frames'/mode
        outdir.mkdir(parents=True,exist_ok=True)
        scene.render.filepath = str(outdir/'jet_')
        bpy.ops.render.render(scene=scene.name, animation=True)
if '--preview' in sys.argv:
    for scene,mode in zip(scenes, ['gas-tracer','gas-heat'] if gas_mode else ['active','passive']):
        scene.render.filepath = str(BASE / f'jet-{mode}.png')
        bpy.ops.render.render(scene=scene.name, write_still=True)
