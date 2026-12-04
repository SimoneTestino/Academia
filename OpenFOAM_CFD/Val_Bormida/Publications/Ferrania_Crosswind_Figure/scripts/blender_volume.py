"""Resample the verified terrain-following tracer and build a portable Blender scene."""

import hashlib
import json
import os
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parents[1]
DEST = Path(os.environ.get("CV_VOLUME_DIR", HERE / "build/blender"))
CACHE = DEST / "resampled.npz"
BLEND = DEST / "Ferrania_OpenFOAM.blend"


def prepare(field_path, optics):
    from scipy.interpolate import RegularGridInterpolator
    from physical_field import cartesian_field

    if hashlib.sha256(field_path.read_bytes()).hexdigest() != optics["field_sha256"]:
        raise ValueError("Field and figure receipt differ")
    axes, tracer = cartesian_field(field_path)
    sample = RegularGridInterpolator(
        tuple(axes[::-1]), np.nan_to_num(tracer), bounds_error=False, fill_value=0
    )
    fluid = RegularGridInterpolator(
        tuple(axes[::-1]),
        np.isfinite(tracer).astype("u1"),
        method="nearest",
        bounds_error=False,
        fill_value=0,
    )
    # The cache covers the printed plume and the downstream numerical boundary.
    step = 0.75
    extent = optics["native_visible_extent_m"]
    coords = [
        np.arange(np.floor(lo / step) * step, np.ceil(hi / step) * step + step / 2, step)
        for lo, hi in zip(extent["minimum_xyz"], extent["maximum_xyz"])
    ]
    x, y, z = coords
    value = np.zeros(tuple(map(len, coords)), dtype="f4")
    zz, yy = np.meshgrid(z, y)
    for i, xi in enumerate(x):
        query = np.stack((zz, yy, np.full_like(zz, xi)), axis=-1)
        value[i] = sample(query) * fluid(query)
    if not (np.isfinite(value).all() and -0.00001 <= value.min() and 0.05 < value.max() <= 1.00001):
        raise ValueError("Invalid normalised scalar in the display cache")
    DEST.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        CACHE,
        tracer=value,
        origin=[axis[0] for axis in coords],
        voxel_size_m=step,
        optics=json.dumps(optics),
    )
    print("Scalar cache", value.shape, float(value.max()))


def build():
    """Generate an editable in-file volume. Blender evaluates the scalar array without sidecars."""
    import bpy
    import math

    with np.load(CACHE) as values:
        tracer = np.ascontiguousarray(values["tracer"], dtype="f4")
        origin = np.asarray(values["origin"])
        spacing = float(values["voxel_size_m"])
        optics = json.loads(str(values["optics"]))

    # The source mesh is a scalar lookup table. The modifier replaces it with a real fog volume.
    mesh = bpy.data.meshes.new("CFD samples · x, y, z ordering")
    mesh.vertices.add(tracer.size)
    scalar = mesh.attributes.new("C_over_Cin", "FLOAT", "POINT")
    scalar.data.foreach_set("value", tracer.ravel())
    mesh.update()
    ob = bpy.data.objects.new("Ferrania · OpenFOAM plume", mesh)
    bpy.context.scene.collection.objects.link(ob)
    ob.rotation_euler.z = math.radians(90 - optics["azimuth_degrees"])
    ob["field_sha256"] = optics["field_sha256"]
    ob["grid_shape_xyz"] = list(tracer.shape)
    ob["origin_xyz_m"] = list(origin)
    ob["voxel_size_m"] = spacing
    ob["scenario"] = (
        "Steady isothermal passive tracer. Ferrania DTM. Wind towards 35 degrees from grid north."
    )
    ob["geometry_scope"] = (
        "Graded DTM and 60 m reference stack in CFD; surrounding plant buildings are illustrative."
    )
    ob["display"] = (
        "Voxel samples are interpolated from the finite-volume field. Density represents optical visibility."
    )

    mat = bpy.data.materials.new("Tracer · burgundy core and diluted fringes")
    mat.diffuse_color = (0.42, 0.022, 0.065, 1)
    mat.use_nodes = True
    nodes = mat.node_tree.nodes
    links = mat.node_tree.links
    nodes.clear()
    out = nodes.new("ShaderNodeOutputMaterial")
    shader = nodes.new("ShaderNodeVolumePrincipled")
    info = nodes.new("ShaderNodeVolumeInfo")
    if "Density Attribute" in shader.inputs:
        shader.inputs["Density Attribute"].default_value = ""
    if "Color Attribute" in shader.inputs:
        shader.inputs["Color Attribute"].default_value = ""
    ramp = nodes.new("ShaderNodeValToRGB")
    ramp.color_ramp.elements[0].color = (0.74, 0.17, 0.22, 1)
    ramp.color_ramp.elements[1].position = 0.35
    ramp.color_ramp.elements[1].color = (0.26, 0.008, 0.035, 1)
    links.new(info.outputs["Density"], ramp.inputs[0])
    links.new(ramp.outputs[0], shader.inputs["Color"])
    links.new(info.outputs["Density"], shader.inputs["Density"])
    links.new(shader.outputs["Volume"], out.inputs["Volume"])
    mesh.materials.append(mat)

    group = bpy.data.node_groups.new(
        "OpenFOAM · sample concentration and reconstruct volume", "GeometryNodeTree"
    )
    group.interface.new_socket(name="Geometry", in_out="INPUT", socket_type="NodeSocketGeometry")
    group.interface.new_socket(name="Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")
    n = group.nodes
    wire = group.links.new

    def node(kind, label, x, y):
        v = n.new(kind)
        v.label = label
        v.location = (x, y)
        return v

    def mathnode(op, a, b, label, x, y):
        v = node("ShaderNodeMath", label, x, y)
        v.operation = op
        for idx, inp in enumerate((a, b)):
            if hasattr(inp, "node"):
                wire(inp, v.inputs[idx])
            else:
                v.inputs[idx].default_value = float(inp)
        return v.outputs[0]

    inp = node("NodeGroupInput", "Packed scalar samples", 0, 200)
    pos = node("GeometryNodeInputPosition", "Voxel position", 0, -60)
    rel = node("ShaderNodeVectorMath", "Position relative to origin", 180, -60)
    rel.operation = "SUBTRACT"
    wire(pos.outputs[0], rel.inputs[0])
    rel.inputs[1].default_value = origin.tolist()
    idx = node("ShaderNodeVectorMath", "Metres to voxel indices", 380, -60)
    idx.operation = "SCALE"
    wire(rel.outputs[0], idx.inputs[0])
    idx.inputs["Scale"].default_value = 1 / spacing
    rnd = node("ShaderNodeVectorMath", "Round to nearest grid point", 580, -60)
    # Add half a voxel before flooring; covers floating point error on exact sample locations.
    rnd.operation = "ADD"
    wire(idx.outputs[0], rnd.inputs[0])
    rnd.inputs[1].default_value = (0.5, 0.5, 0.5)
    fl = node("ShaderNodeVectorMath", "Integer indices", 780, -60)
    fl.operation = "FLOOR"
    wire(rnd.outputs[0], fl.inputs[0])
    dot = node("ShaderNodeVectorMath", "C order: x * ny * nz + y * nz + z", 980, -60)
    dot.operation = "DOT_PRODUCT"
    wire(fl.outputs[0], dot.inputs[0])
    dot.inputs[1].default_value = (tracer.shape[1] * tracer.shape[2], tracer.shape[2], 1)
    attr = node("GeometryNodeInputNamedAttribute", "Dimensionless tracer", 800, 270)
    attr.data_type = "FLOAT"
    attr.inputs["Name"].default_value = "C_over_Cin"
    q = node("GeometryNodeSampleIndex", "Native tracer sampled for display", 1200, 260)
    q.data_type = "FLOAT"
    q.domain = "POINT"
    wire(inp.outputs["Geometry"], q.inputs["Geometry"])
    wire(attr.outputs["Attribute"], q.inputs["Value"])
    wire(dot.outputs["Value"], q.inputs["Index"])

    def band(cut, power, gain, label, y):
        diff = mathnode("SUBTRACT", q.outputs["Value"], cut, label + " cutoff", 1410, y)
        nonneg = mathnode("MAXIMUM", diff, 0, label + " positive part", 1590, y)
        p = mathnode("POWER", nonneg, power, label + " transfer", 1770, y)
        return mathnode("MULTIPLY", p, gain, label + " extinction", 1950, y)

    shell = band(
        optics["cutoff_C_over_Cin"],
        optics["shell_power"],
        optics["shell_gain"],
        "Diluted shell",
        340,
    )
    core = band(
        optics["core_cutoff_C_over_Cin"], optics["core_power"], optics["core_gain"], "Core", 20
    )
    combined = mathnode("ADD", shell, core, "Optical density", 2130, 260)
    cube = node("GeometryNodeVolumeCube", "Reconstruct physical volume in local metres", 2300, 260)
    cube.inputs["Min"].default_value = origin.tolist()
    cube.inputs["Max"].default_value = (origin + (np.array(tracer.shape) - 1) * spacing).tolist()
    for axis, dim in zip("XYZ", tracer.shape):
        cube.inputs["Resolution " + axis].default_value = dim
    wire(combined, cube.inputs["Density"])
    assign = node("GeometryNodeSetMaterial", "Burgundy optical transfer", 2520, 260)
    assign.inputs["Material"].default_value = mat
    wire(cube.outputs[0], assign.inputs["Geometry"])
    output = node("NodeGroupOutput", "Display", 2740, 260)
    wire(assign.outputs[0], output.inputs["Geometry"])
    ob.modifiers.new("CFD scalar to volume", "NODES").node_group = group
    bpy.context.scene.render.film_transparent = False
    for screen in bpy.data.screens:
        for area in screen.areas:
            if area.type == "VIEW_3D":
                space = area.spaces.active
                space.region_3d.view_perspective = "CAMERA"
                space.overlay.show_overlays = False
                space.clip_end = 3500
                space.shading.type = "MATERIAL"
    # Keep both editorial viewpoints in the standalone file.
    from mathutils import Vector

    active_cam = bpy.context.scene.camera
    active_cam.name = "Front elevation · tipping hall"
    camera = bpy.data.cameras.new("Valley panorama")
    secondary = bpy.data.objects.new("Valley panorama · crosswind", camera)
    bpy.context.scene.collection.objects.link(secondary)
    secondary.location = (370.5, 31, 120.3)
    secondary.rotation_euler = (
        (Vector((32.4, 54.5, 43.6)) - secondary.location).to_track_quat("-Z", "Y").to_euler()
    )
    camera.type = "PERSP"
    camera.sensor_fit = "HORIZONTAL"
    camera.sensor_width = 36
    camera.lens = 41
    camera.clip_start = 0.1
    camera.clip_end = 3500
    for screen in bpy.data.screens:
        for area in screen.areas:
            for space in area.spaces:
                if space.type == "FILE_BROWSER" and space.params:
                    # A shorter value can leave the old home name after a C-string
                    # terminator in Blender's fixed-size File Browser directory.
                    # Overwrite that existing buffer before installing the portable path.
                    space.params.directory = b"/" * 1000
                    space.params.directory = b"//"
    # Packed geographical inputs remain portable when this file is shared.
    for pic in bpy.data.images:
        if pic.source == "FILE":
            if not pic.packed_file:
                pic.pack()
            filename = "//" + Path(pic.filepath).name
            for entry in pic.packed_files:
                if not entry.is_property_readonly("filepath"):
                    entry.filepath = "/" * 900
                    entry.filepath = filename
            # Blender stores these paths in fixed-size C buffers. Clear any
            # previous local path before storing the shareable relative path.
            pic.filepath_raw = "/" * 900
            pic.filepath_raw = filename
    bpy.context.scene.render.filepath = "/" * 900
    bpy.context.scene.render.filepath = "//renders/Ferrania"
    bpy.context.preferences.filepaths.save_version = 0
    bpy.ops.wm.save_as_mainfile(filepath=str(BLEND), compress=True)
    print("Saved portable OpenFOAM field", BLEND, tracer.shape, optics["field_sha256"])


if __name__ == "__main__":
    import sys

    if "bpy" in sys.modules:
        build()
    else:
        import argparse

        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("field", type=Path)
        parser.add_argument("receipt", type=Path)
        args = parser.parse_args()
        prepare(args.field, json.loads(args.receipt.read_text()))
