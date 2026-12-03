"""Build a self-contained Blender scene of the full-scale axisymmetric hot-air case.

blender -b -t 2 -P build_blender.py -- field.json industrial-stack.blend
blender -b -t 2 industrial-stack.blend -P build_blender.py -- --verify field.json
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import bpy
import numpy as np
from mathutils import Vector


INK=(.045,.025,.012)
PAPER=(.94,.88,.76)
T_COLOURS=[PAPER,(.93,.75,.49),(.85,.51,.23),(.62,.27,.11),(.34,.10,.045)]
W_COLOURS=[(.10,.18,.27),(.38,.47,.45),(.61,.60,.44),(.81,.71,.31),(.98,.86,.27)]
FACE_FIELDS=("temperature_C","vertical_speed_m_s","native_radius_m","native_height_m")
STEP=1.0
SECTION_X=65.


def material(name,rgb):
    mat=bpy.data.materials.new(name)
    mat.diffuse_color=(*rgb,1)
    mat.use_nodes=True
    tree=mat.node_tree
    out=tree.nodes.get("Material Output")
    em=tree.nodes.new("ShaderNodeEmission")
    em.inputs["Color"].default_value=(*rgb,1)
    tree.links.new(em.outputs[0],out.inputs["Surface"])
    return mat


def interpolated_colour(stops,fraction):
    t=max(0.,min(1.,fraction))*(len(stops)-1)
    i=min(int(t),len(stops)-2)
    return tuple(a+(b-a)*(t-i) for a,b in zip(stops[i],stops[i+1]))


def mesh(name,verts,faces):
    m=bpy.data.meshes.new(name)
    m.from_pydata(verts,[],faces)
    m.update()
    obj=bpy.data.objects.new(name,m)
    bpy.context.scene.collection.objects.link(obj)
    return obj


def face_field(data):
    r,z=data["r_edges_m"],data["z_edges_m"]
    verts=[(sign*x,0,h) for sign in (-1,1) for h in z for x in r]
    stride=len(r)
    half=len(r)*len(z)
    faces,attrs,indices=[],[],[]
    for iz,h in enumerate(data["z_m"]):
        for ir,radius in enumerate(data["r_m"]):
            temp=data["temperature_C"][iz][ir]
            w=data["vertical_speed_m_s"][iz][ir]
            if temp is None:
                assert w is None and h<data["stack_height_m"] and radius<data["radius_m"]
                continue
            for side,(value,lo,hi) in enumerate(((temp,10.,140.),(w,-.25,13.))):
                v=side*half+iz*stride+ir
                face=(v,v+1,v+1+stride,v+stride)
                faces.append(tuple(reversed(face)) if side==0 else face)
                attrs.append((temp,w,radius,h))
                indices.append(side*48+round(47*min(1.,max(0.,(value-lo)/(hi-lo)))))
    obj=mesh("02 · Meridional section | select mesh faces to read both fields",verts,faces)
    obj.location.x=SECTION_X
    obj["axes"]="Left: T (°C); right: signed vertical velocity w (m/s). Mirrored axisymmetric section."
    for k,j in zip(FACE_FIELDS,range(4)):
        att=obj.data.attributes.new(k,"FLOAT","FACE")
        att.data.foreach_set("value",np.array(attrs,dtype=np.float32)[:,j].copy())
    for key,palette in (("T",T_COLOURS),("w",W_COLOURS)):
        for i in range(48):
            obj.data.materials.append(material(f"{key} | swatch {i:02}",interpolated_colour(palette,i/47)))
    obj.data.polygons.foreach_set("material_index",indices)
    return obj


def volume(data,section):
    # Generate the actual Blender Volume internally; no external VDB path is required.
    obj=mesh("01 · Temperature excess | 3D volume",[],[])
    tree=bpy.data.node_groups.new("Revolve the native hot-air temperature field","GeometryNodeTree")
    tree.interface.new_socket(name="Geometry",in_out="OUTPUT",socket_type="NodeSocketGeometry")
    mod=obj.modifiers.new("Native cylindrical field · 1 m display voxels","NODES")
    mod.node_group=tree
    def node(kind):
        return tree.nodes.new(kind)
    def feed(socket,value):
        if isinstance(value,bpy.types.NodeSocket):tree.links.new(value,socket)
        else:socket.default_value=value
    def maths(op,a,b):
        n=node("ShaderNodeMath");n.operation=op
        feed(n.inputs[0],a);feed(n.inputs[1],b)
        return n.outputs[0]
    pos=node("GeometryNodeInputPosition")
    sep=node("ShaderNodeSeparateXYZ");feed(sep.inputs[0],pos.outputs[0])
    x,y,z=sep.outputs
    r=maths("POWER",maths("ADD",maths("MULTIPLY",x,x),maths("MULTIPLY",y,y)),.5)
    meridian=node("ShaderNodeCombineXYZ");feed(meridian.inputs["X"],r);feed(meridian.inputs["Z"],z)
    info=node("GeometryNodeObjectInfo");info.transform_space="ORIGINAL";info.inputs["Object"].default_value=section
    attribute=node("GeometryNodeInputNamedAttribute");attribute.data_type="FLOAT";attribute.inputs["Name"].default_value="temperature_C"
    sample=node("GeometryNodeSampleNearestSurface");sample.data_type="FLOAT"
    feed(sample.inputs["Mesh"],info.outputs["Geometry"])
    feed(sample.inputs["Value"],attribute.outputs["Attribute"])
    feed(sample.inputs["Sample Position"],meridian.outputs[0])
    excess=maths("MAXIMUM",maths("SUBTRACT",sample.outputs["Value"],data["ambient_C"]),0)
    fraction=maths("DIVIDE",excess,data["exit_C"]-data["ambient_C"])
    within=maths("LESS_THAN",r,data["r_edges_m"][-1])
    outside_wall=maths("MAXIMUM",maths("GREATER_THAN",r,data["radius_m"]),maths("GREATER_THAN",z,data["stack_height_m"]))
    density=maths("MULTIPLY",fraction,maths("MULTIPLY",within,outside_wall))
    grid=node("GeometryNodeVolumeCube")
    rad=math.ceil(data["r_edges_m"][-1]);top=math.ceil(data["z_edges_m"][-1])
    grid.inputs["Min"].default_value=(-rad+.5,-rad+.5,.5);grid.inputs["Max"].default_value=(rad-.5,rad-.5,top-.5)
    for k,n in zip("XYZ",(rad*2,rad*2,top)):
        grid.inputs["Resolution "+k].default_value=n
    feed(grid.inputs["Density"],maths("MULTIPLY",density,maths("LESS_THAN",z,data["z_edges_m"][-1])))
    m=bpy.data.materials.new("Thermal excess | optical transfer")
    m.use_nodes=True;nt=m.node_tree;nt.nodes.remove(nt.nodes.get("Principled BSDF"))
    pr=nt.nodes.new("ShaderNodeVolumeAbsorption")
    pr.inputs["Color"].default_value=(.13,.37,.69,1)
    attr=nt.nodes.new("ShaderNodeAttribute");attr.attribute_name="density"
    gain=nt.nodes.new("ShaderNodeMath");gain.operation="MULTIPLY";gain.inputs[1].default_value=.32
    nt.links.new(attr.outputs["Fac"],gain.inputs[0]);nt.links.new(gain.outputs[0],pr.inputs["Density"])
    nt.links.new(pr.outputs["Volume"],nt.nodes.get("Material Output").inputs["Volume"])
    setmat=node("GeometryNodeSetMaterial");setmat.inputs["Material"].default_value=m
    feed(setmat.inputs["Geometry"],grid.outputs["Volume"])
    out=node("NodeGroupOutput");feed(out.inputs["Geometry"],setmat.outputs["Geometry"])
    obj["display scalar"]="max((T − 10 °C) / 130 °C, 0), sampled on a 1 m display grid; optical density only."
    obj["volume reconstruction"]="Axisymmetric revolution of the 4-degree wedge; no independent azimuthal turbulence."
    return obj


def cylinder(name,radius,height,location_x,mat):
    # Open rim; the radial domain has no CFD cells inside the physical shaft.
    n=64
    verts=[(radius*math.cos(2*math.pi*i/n),radius*math.sin(2*math.pi*i/n),z) for z in (0,height) for i in range(n)]
    faces=[(i,(i+1)%n,n+(i+1)%n,n+i) for i in range(n)]
    obj=mesh(name,verts,faces);obj.location.x=location_x;obj.data.materials.append(mat)
    obj["outer_radius_m"]=radius
    obj["outlet_height_m"]=height
    return obj


def label(txt,x,z,size,mat,align="LEFT"):
    data=bpy.data.curves.new(txt,"FONT")
    data.body=txt;data.size=size;data.align_x=align
    obj=bpy.data.objects.new(txt,data);bpy.context.scene.collection.objects.link(obj)
    obj.location=(x,-2.,z);obj.rotation_euler.x=math.pi/2;data.materials.append(mat)
    return obj


def scale_bar(x,z,title,labels,stops,ink):
    width=38.
    label(title,x,z+2.9,1.9,ink)
    for i in range(24):
        x0=x+width*i/24;x1=x+width*(i+1)/24
        patch=mesh(f"{title} · {i:02}",[(x0,-1,z),(x1,-1,z),(x1,-1,z+1.5),(x0,-1,z+1.5)],[(0,1,2,3)])
        patch.data.materials.append(material(f"{title} · key {i:02}",interpolated_colour(stops,i/23)))
    for i,word in enumerate(labels):
        label(word,x+width*i/(len(labels)-1),z-2.5,1.7,ink,("LEFT" if i==0 else "RIGHT" if i==len(labels)-1 else "CENTER"))


def setup(data,src,out):
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene=bpy.context.scene
    scene.name="37 · Industrial-scale stack | continuous hot air"
    scene.unit_settings.system="METRIC"
    scene.unit_settings.length_unit="METERS"
    scene.world=bpy.data.worlds.new("Paper | warm background")
    scene.world.use_nodes=True
    scene.world.node_tree.nodes["Background"].inputs[0].default_value=(.77,.71,.61,1)
    scene.view_settings.view_transform="Standard"
    ink=material("Ink",INK)
    stack_mat=material("Stack | section wall",(.22,.18,.15))
    dark=material("Datum and ticks",(.40,.35,.29))
    section=face_field(data)
    volume(data,section)
    for x in (0.,SECTION_X):
        cylinder(f"60 m stack | {x:g}",data["radius_m"],data["stack_height_m"],x,stack_mat)
    for z in (0,30,60,90,120,150):
        x=SECTION_X-data["r_edges_m"][-1]
        label(f"{z:g}",x-2,z-.65,1.8,ink,"RIGHT")
        mesh(f"Height tick {z}",[(x-1.6,0,z-.1),(x,0,z-.1),(x,0,z+.1),(x-1.6,0,z+.1)],[(0,1,2,3)]).data.materials.append(dark)
    label("Thermal excess",0,160,3.0,ink,"CENTER")
    label("3D · temperature above ambient",0,156,1.95,ink,"CENTER")
    label("Meridional section",SECTION_X,160,3.0,ink,"CENTER")
    label("Height above ground (m)",SECTION_X,156,1.95,ink,"CENTER")
    label("60 m outlet", -3.4,59.7,1.7,ink,"RIGHT")
    label("Calm air  ·  10 °C ambient  ·  140 °C at outlet", -16,-10.,1.7,ink)
    label("100 s  ·  idealised axisymmetric case", -16,-13.,1.7,ink)
    scale_bar(SECTION_X-40.,-8.,"Temperature (°C)",("10","75","140"),T_COLOURS,ink)
    scale_bar(SECTION_X+2.,-8.,"Vertical velocity (m/s)",("−0.25","6.38","13"),W_COLOURS,ink)
    raw=src.read_bytes()
    text=bpy.data.texts.new("field.json");text.write(raw.decode())
    guide=bpy.data.texts.new("00 · Read the field")
    guide.write("Industrial-scale hot air · independent educational scenario\n\n"
        "The cylinder represents the 60 m outlet above ground, internal diameter 2.612 m (rounded). The source is continuously supplied. This is the 100 s fine-grid snapshot in calm, 10 °C air, with 140 °C at the outlet.\n\n"
        "Left is a three-dimensional display of temperature excess. Orbit the scene to inspect the volume. It is not a visible-pollutant forecast. The cylinder is the only represented solid. The 1 m voxels sample the native axisymmetric cell that contains each voxel centre. Colour and opacity only help see the temperature excess.\n\n"
        "The second representation uses native face boundaries. Its left half shows temperature; its right half shows signed vertical velocity. Select the meridional mesh and open a Spreadsheet editor on Face. Read temperature_C, vertical_speed_m_s, native_radius_m and native_height_m. Values have the same 0.001 precision as the supplied field. Both halves share the same 7,808 original axisymmetric cells. There are no fluid values inside the shaft.\n\n"
        "Source: OpenFOAM hot fine-mesh field, OpenFOAM_CFD/Val_Bormida/thermal/industrial_stack. Rebuild with case.py, evaluate.py and build_blender.py. field.json is embedded in this file. To append to another Blender project use File > Append > Scene.\n")
    scene["field_sha256"]=hashlib.sha256(raw).hexdigest()
    scene["stack_height_m"]=data["stack_height_m"];scene["solver_time_s"]=data["integration_s"]
    scene["author"]="Simone Testino";scene["publisher"]="ColivingLiguria S.r.l."
    scene["scope"]="Independent idealised simulation, no site-specific impact assessment."
    camera_data=bpy.data.cameras.new("Study plate")
    cam=bpy.data.objects.new("Camera | full section",camera_data);scene.collection.objects.link(cam)
    target=Vector((42,0,73))
    cam.location=target+Vector((0,-260,0))
    cam.rotation_euler=(target-cam.location).to_track_quat("-Z","Y").to_euler()
    camera_data.type="ORTHO";camera_data.ortho_scale=185;camera_data.clip_end=700;scene.camera=cam
    scene.render.engine="CYCLES";scene.cycles.samples=32;scene.cycles.use_denoising=False
    scene.render.resolution_x=1190;scene.render.resolution_y=1400;scene.render.resolution_percentage=100
    for screen in bpy.data.screens:
        for area in screen.areas:
            for space in area.spaces:
                if space.type=="FILE_BROWSER" and space.params:
                    space.params.directory=b"//"
        for area in screen.areas:
            if area.type=="VIEW_3D":
                s=area.spaces.active;s.shading.type="SOLID";s.shading.color_type="MATERIAL";s.shading.light="FLAT"
                s.shading.background_type="VIEWPORT";s.shading.background_color=(.77,.71,.61)
                s.overlay.show_overlays=False;s.clip_end=800
                s.region_3d.view_distance=180;s.region_3d.view_location=target
                s.region_3d.view_rotation=cam.rotation_euler.to_quaternion();s.region_3d.view_perspective="CAMERA"
    bpy.context.preferences.filepaths.save_version=0
    bpy.ops.wm.save_as_mainfile(filepath=str(out),compress=True,relative_remap=False)


def verify(src):
    data=json.loads(src.read_bytes());scene=bpy.context.scene
    assert len(bpy.data.scenes)==1 and scene["field_sha256"]==hashlib.sha256(src.read_bytes()).hexdigest()
    assert bpy.data.texts["field.json"].as_string()==src.read_text()
    obj=next(o for o in scene.objects if o.name.startswith("02 ·"))
    expected=[]; bounds=[]
    for iz,h in enumerate(data["z_m"]):
        for ir,r in enumerate(data["r_m"]):
            t,w=data["temperature_C"][iz][ir],data["vertical_speed_m_s"][iz][ir]
            if t is None:continue
            expected.extend([(t,w,r,h)]*2)
            for sign in (-1,1):
                xx=sorted(sign*x for x in data["r_edges_m"][ir:ir+2])
                bounds.append([*xx,*data["z_edges_m"][iz:iz+2]])
    assert len(expected)==len(obj.data.polygons)==15616
    for idx,field in enumerate(FACE_FIELDS):
        actual=np.empty(len(expected),np.float32)
        obj.data.attributes[field].data.foreach_get("value",actual)
        assert np.array_equal(actual,np.array(expected,dtype=np.float32)[:,idx])
    verts=obj.data.vertices
    for poly,expected_bound in zip(obj.data.polygons,bounds):
        c=[verts[i].co for i in poly.vertices]
        measured=[min(p.x for p in c),max(p.x for p in c),min(p.z for p in c),max(p.z for p in c)]
        assert np.allclose(measured,expected_bound,rtol=0,atol=8e-6)
    obj=next(o for o in scene.objects if o.name.startswith("01 ·"))
    mod=obj.modifiers[0];tree=mod.node_group
    grid=next(node for node in tree.nodes if node.bl_idname=="GeometryNodeVolumeCube")
    assert [grid.inputs["Resolution "+k].default_value for k in "XYZ"]==[84,84,152]
    assert grid.inputs["Density"].is_linked and len(bpy.utils.blend_paths())==0
    assert next(n for n in tree.nodes if n.bl_idname=="GeometryNodeObjectInfo").inputs["Object"].default_value.name.startswith("02 ·")
    assert next(n for n in tree.nodes if n.bl_idname=="GeometryNodeInputNamedAttribute").inputs["Name"].default_value=="temperature_C"
    dg=bpy.context.evaluated_depsgraph_get()
    ev=obj.evaluated_get(dg);geo=ev.evaluated_geometry()
    v=geo.volume;assert v and [g.name for g in v.grids]==["density"]
    assert np.allclose(v.grids[0].matrix_object,np.array([[1,0,0,-41.5],[0,1,0,-41.5],[0,0,1,.5],[0,0,0,1]]))
    # Sample the evaluated volume on voxel centres, independently of the face display.
    positions=[(x,y,z) for x in (.5,1.5,3.5,11.5,33.5) for y in (.5,2.5,30.5) for z in (5.5,59.5,60.5,70.5,99.5,125.5,149.5)]
    probe=mesh("Temporary verification points",positions,[])
    nt=bpy.data.node_groups.new("Temporary numerical readback","GeometryNodeTree")
    for mode in ("INPUT","OUTPUT"):nt.interface.new_socket(name="Geometry",in_out=mode,socket_type="NodeSocketGeometry")
    mod=probe.modifiers.new("Temporary verification","NODES");mod.node_group=nt
    info=nt.nodes.new("GeometryNodeObjectInfo");info.inputs["Object"].default_value=obj
    named=nt.nodes.new("GeometryNodeGetNamedGrid");named.inputs["Name"].default_value="density"
    nt.links.new(info.outputs["Geometry"],named.inputs["Volume"])
    sample=nt.nodes.new("GeometryNodeSampleGrid");nt.links.new(named.outputs["Grid"],sample.inputs["Grid"])
    nt.links.new(nt.nodes.new("GeometryNodeInputPosition").outputs[0],sample.inputs["Position"])
    store=nt.nodes.new("GeometryNodeStoreNamedAttribute");store.domain="POINT";store.data_type="FLOAT";store.inputs["Name"].default_value="probe"
    nt.links.new(sample.outputs[0],store.inputs["Value"]);nt.links.new(nt.nodes.new("NodeGroupInput").outputs[0],store.inputs["Geometry"])
    nt.links.new(store.outputs[0],nt.nodes.new("NodeGroupOutput").inputs[0])
    dg.update();sampled=probe.evaluated_get(dg).data.attributes["probe"]
    measured=np.empty(len(positions),np.float32);sampled.data.foreach_get("value",measured)
    expected=[]
    for x,y,z in positions:
        r=math.hypot(x,y)
        ii=np.searchsorted(data["r_edges_m"],r,side="right")-1
        jj=np.searchsorted(data["z_edges_m"],z,side="right")-1
        temp=data["temperature_C"][jj][ii] if ii<len(data["r_m"]) else None
        expected.append(max(0,(temp-data["ambient_C"])/(data["exit_C"]-data["ambient_C"])) if temp is not None else 0)
    assert np.allclose(measured,expected,rtol=0,atol=2e-6),(max(abs(measured-expected)),measured[:7],expected[:7])
    bpy.data.objects.remove(probe,do_unlink=True)
    assert len([o for o in scene.objects if o.get("outlet_height_m")==60])==2
    print("VERIFIED: 7,808 physical cells; 15,616 display faces; all edges, temperatures and speeds; self-contained 3D volume, 1 m spacing and 105 native-matched voxel probes.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify",action="store_true")
    cli.add_argument("field",type=Path);cli.add_argument("out",type=Path,nargs="?")
    args=cli.parse_args(sys.argv[sys.argv.index("--")+1:])
    if args.verify:verify(args.field)
    elif args.out:setup(json.loads(args.field.read_bytes()),args.field,args.out.resolve())
    else:cli.error("provide an output .blend or use --verify")
