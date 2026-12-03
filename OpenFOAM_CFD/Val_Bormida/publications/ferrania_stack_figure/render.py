"""Render a grayscale virtual plant on Ferrania terrain, with the native stack thermal field."""

from pathlib import Path
import collections, json, math
import bpy
import numpy as np
from mathutils import Vector
from bpy_extras.object_utils import world_to_camera_view

HERE = Path(__file__).resolve().parent
INPUTS = HERE / "inputs"
BUILD = HERE / "build"
BUILD.mkdir(exist_ok=True)
bpy.ops.wm.read_factory_settings(use_empty=True)
scene = bpy.context.scene


def material(name, rgb, metal=0):
    m = bpy.data.materials.new(name)
    m.diffuse_color = (*rgb, 1)
    m.use_nodes = True
    p = m.node_tree.nodes.get("Principled BSDF")
    p.inputs["Base Color"].default_value = (*rgb, 1)
    p.inputs["Roughness"].default_value = 0.73
    p.inputs["Metallic"].default_value = metal
    return m


def gray(name, x):
    return material(name, (x, x, x))


materials = {
    k: gray(k, v)
    for k, v in {
        "chalk": 0.76,
        "porcelain": 0.51,
        "sheet": 0.27,
        "concrete": 0.34,
        "roof": 0.115,
        "steel": 0.065,
        "shadow": 0.020,
        "glass": 0.035,
        "terrain": 0.86,
        "contours": 0.57,
        "asphalt": 0.26,
        "white": 0.92,
    }.items()
}


def mesh(name, verts, faces, mat, smooth=False):
    me = bpy.data.meshes.new(name)
    me.from_pydata(verts, [], faces)
    me.update()
    ob = bpy.data.objects.new(name, me)
    scene.collection.objects.link(ob)
    me.materials.append(materials[mat])
    if smooth:
        me.polygons.foreach_set("use_smooth", np.ones(len(faces), dtype=bool))
    return ob


layers = collections.defaultdict(lambda: [[], []])


def add(group, mat, v, f):
    verts, faces = layers[group, mat]
    off = len(verts)
    verts.extend(v)
    faces.extend([tuple(i + off for i in face) for face in f])


def box(group, mat, center, extent):
    x, y, z = center
    a, b, c = [s / 2 for s in extent]
    verts = [(x + u * a, y + v * b, z + w * c) for w in (-1, 1) for v in (-1, 1) for u in (-1, 1)]
    add(
        group,
        mat,
        verts,
        [(0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (1, 3, 7, 5), (3, 2, 6, 7), (2, 0, 4, 6)],
    )


def tube(group, mat, p1, p2, ra, rb=None, n=18):
    a = Vector(p1)
    b = Vector(p2)
    d = (b - a).normalized()
    u = d.cross(Vector((0, 0, 1)) if abs(d.z) < 0.92 else Vector((0, 1, 0))).normalized()
    v = d.cross(u)
    rings = [
        [
            tuple(c + r * (math.cos(k * math.tau / n) * u + math.sin(k * math.tau / n) * v))
            for k in range(n)
        ]
        for c, r in [(a, ra), (b, rb if rb is not None else ra)]
    ]
    add(
        group,
        mat,
        rings[0] + rings[1],
        [tuple(range(n - 1, -1, -1)), tuple(range(n, n * 2))]
        + [(k, (k + 1) % n, n + (k + 1) % n, n + k) for k in range(n)],
    )


def duct(group, mat, coords, r):
    for a, b in zip(coords, coords[1:]):
        tube(group, mat, a, b, r)


def building(group, x, y, L, W, H, rise=1.6):
    box(group, "chalk", (x, y, H / 2 + 0.5), (L, W, H))
    # Shallow pitched industrial roof with longitudinal standing seams.
    verts = [
        (x + a * L / 2, y + b * W / 2, H + 0.55) for a, b in ((-1, -1), (1, -1), (1, 1), (-1, 1))
    ] + [(x - L / 2, y, H + rise + 0.55), (x + L / 2, y, H + rise + 0.55)]
    add(group, "sheet", verts, [(0, 1, 5, 4), (4, 5, 2, 3), (0, 4, 3), (1, 2, 5)])
    count = round(L / 3.5)
    for k in range(count + 1):
        a = x - L / 2 + k * L / count
        duct(
            group,
            "porcelain",
            [(a, y - W / 2, H + 0.65), (a, y, H + rise + 0.65), (a, y + W / 2, H + 0.65)],
            0.115,
        )
        for side in (-1, 1):
            box(
                group,
                "porcelain",
                (a, y + side * (W / 2 + 0.08), H / 2 + 0.5),
                (0.27, 0.20, H - 0.25),
            )
    for side in (-1, 1):
        box(group, "roof", (x, y + side * (W / 2 + 0.06), H - 2.9), (L - 0.8, 0.17, 1.35))
        for a in range(1, math.floor(L / 4) + 1):
            box(
                group,
                "chalk",
                (x - L / 2 + a * 4, y + side * (W / 2 + 0.19), H - 2.9),
                (0.16, 0.18, 1.5),
            )
    box(group, "porcelain", (x, y, 0.9), (L + 1, W + 1, 1.6))


def shop_door(group, x, y, w, h):
    box(group, "roof", (x, y, h / 2 + 0.25), (w, 0.18, h))
    for z in np.arange(1, h, 0.72):
        box(group, "sheet", (x, y - 0.12, float(z)), (w - 0.15, 0.12, 0.08))


def silo(x, y):
    group = "Dry reagent silos"
    r = 2.65
    for xx in (-1.9, 1.9):
        for yy in (-1.9, 1.9):
            tube(group, "steel", (x + xx, y + yy, 0.4), (x + xx, y + yy, 6.4), 0.16, n=8)
    tube(group, "sheet", (x, y, 3.8), (x, y, 7.5), 0.64, r)
    tube(group, "porcelain", (x, y, 7.5), (x, y, 20), r)
    tube(group, "sheet", (x, y, 20), (x, y, 21.2), r, 0.45)
    for z in [8, 12, 16, 19.7]:
        tube(group, "roof", (x, y, z), (x, y, z + 0.12), r + 0.07, n=24)


def land():
    terrain = np.load(INPUTS / "terrain.npz")
    xy = terrain["xy"]
    g = terrain["ground"]
    n = len(xy)
    v = [(float(x), float(y), float(g[j, i])) for j, y in enumerate(xy) for i, x in enumerate(xy)]
    f = [
        (j * n + i, j * n + i + 1, (j + 1) * n + i + 1, (j + 1) * n + i)
        for j in range(n - 1)
        for i in range(n - 1)
    ]
    mesh("Ferrania · registered terrain", v, f, "terrain", True)
    material = materials["terrain"]
    nodes = material.node_tree.nodes
    links = material.node_tree.links
    uv = nodes.new("ShaderNodeTexCoord")
    texture = nodes.new("ShaderNodeTexImage")
    texture.image = bpy.data.images.load(str(INPUTS / "aerial.jpg"))
    links.new(uv.outputs["Generated"], texture.inputs["Vector"])
    links.new(texture.outputs["Color"], nodes.get("Principled BSDF").inputs["Base Color"])
    cur = bpy.data.curves.new("5 m contours", "CURVE")
    cur.dimensions = "3D"
    cur.bevel_depth = 0.105
    cur.bevel_resolution = 0
    cur.resolution_u = 1
    for row in json.loads((INPUTS / "contours.json").read_text()):
        points = np.array(row["line"])
        ix = np.clip((points[:, 0] - xy[0]) / 10, 0, n - 1.00001)
        iy = np.clip((points[:, 1] - xy[0]) / 10, 0, n - 1.00001)
        i = ix.astype(int)
        j = iy.astype(int)
        fx = ix - i
        fy = iy - j
        heights = (
            g[j, i] * (1 - fx) * (1 - fy)
            + g[j, i + 1] * fx * (1 - fy)
            + g[j + 1, i] * (1 - fx) * fy
            + g[j + 1, i + 1] * fx * fy
        )
        spline = cur.splines.new("POLY")
        spline.points.add(len(points) - 1)
        spline.points.foreach_set(
            "co",
            np.column_stack((points, heights + 0.24, np.ones(len(points)))).astype("f4").ravel(),
        )
    ob = bpy.data.objects.new("Ferrania · terrain contours", cur)
    scene.collection.objects.link(ob)
    cur.materials.append(materials["contours"])


land()
box("Works yard", "asphalt", (25, -8, 0.10), (142, 76, 0.28))
box("Production platform", "concrete", (25, -5, 0.43), (129, 59, 0.55))
building("Furnace and boiler hall", 33, 6, 38, 26, 32, 1.8)
building("Reception bunker", 65, 7, 26, 25, 23, 1.5)
building("Tipping hall", 75, -12, 28, 21, 12, 0.9)
for x in [65, 74.9, 84.8]:
    shop_door("Tipping hall", x, -22.6, 6, 7)
building("Steam turbine hall", 34, -18, 38, 15, 12, 1.2)
for k in range(4):
    x = 20 + k * 9.3
    box("Turbine roof ventilators", "roof", (x, -18, 14.4), (5.4, 6.7, 0.45))
    for yy in (-20, -16):
        tube("Turbine roof ventilators", "concrete", (x, yy, 14.55), (x, yy, 15), 1.25, n=20)
        tube("Turbine roof ventilators", "shadow", (x, yy, 15), (x, yy, 15.07), 0.90, n=20)
for x in [22, 30, 38, 46]:
    box("Boiler clerestories", "sheet", (x, 6, 34.8), (3.4, 13.4, 1.1))
for x in [-17, -10, -3]:
    silo(x, -13)
# Two fabric filters have hopper bottoms carried on a steel frame.
for y in [4.5, 12.5]:
    for x in [-15, -7, 1]:
        box("Flue-gas filters", "sheet", (x, y, 11.3), (7.7, 6.7, 8))
        tube("Flue-gas filters", "concrete", (x, y, 4.2), (x, y, 7.3), 0.75, 3.65, n=4)
        for xx in (-3.0, 3.0):
            for yy in (-2.4, 2.4):
                box("Filter supports", "steel", (x + xx, y + yy, 3.9), (0.30, 0.30, 7.6))
        box("Filter roof", "porcelain", (x, y, 15.6), (8, 7.3, 0.55))
duct(
    "Main flue ducts",
    "concrete",
    [(13, 9, 23), (8, 9, 23), (5, 9, 20), (5, 9, 16.3), (-17, 9, 16.3)],
    1.65,
)
duct(
    "Outlet duct",
    "sheet",
    [(-18, 10, 12), (-22, 10, 12), (-25, 7, 11), (-25, 0, 11), (-6, 0, 11), (-4, 0, 8), (0, 0, 8)],
    1.45,
)
# The outer chimney tapers to the 2.612 m equivalent outlet.
tube("60 m stack", "porcelain", (0, 0, 0.7), (0, 0, 60), 2.72, 1.30583, n=48)
tube("Stack lip", "steel", (0, 0, 59.45), (0, 0, 60), 1.44, 1.41, n=48)
tube("Stack bore", "shadow", (0, 0, 60), (0, 0, 60.02), 1.27, n=48)
for z in [16, 36, 51.5]:
    rad = 2.72 - (z - 0.7) / 59.3 * (2.72 - 1.30583)
    tube("Inspection platforms", "steel", (0, 0, z), (0, 0, z + 0.20), rad + 0.57, n=36)
for z in np.arange(4, 51, 2.0):
    rad = 2.72 - (z - 0.7) / 59.3 * (2.72 - 1.30583)
    box("Stack access rungs", "steel", (0, -rad - 0.21, float(z)), (0.54, 0.18, 0.09))
for a in [-36, -18, 0, 18, 36, 54, 72, 86]:
    box("Yard edge markings", "porcelain", (a, -39, 0.28), (5, 0.21, 0.03))
for group, mat in list(layers):
    mesh(group + " · " + mat, *layers[group, mat], mat)
scene.world = bpy.data.worlds.new("Overcast studio")
scene.world.use_nodes = True
scene.world.node_tree.nodes["Background"].inputs[0].default_value = (0.94, 0.94, 0.94, 1)
scene.world.node_tree.nodes["Background"].inputs[1].default_value = 0.42
sun = bpy.data.lights.new("Soft afternoon light", "SUN")
sun.energy = 2.7
sun.angle = math.radians(15)
obj = bpy.data.objects.new("Soft afternoon light", sun)
scene.collection.objects.link(obj)
obj.rotation_euler = Vector((0.55, 0.45, -1)).to_track_quat("-Z", "Y").to_euler()
cam = bpy.data.cameras.new("Architectural camera")
co = bpy.data.objects.new("Architectural camera", cam)
scene.collection.objects.link(co)
scene.camera = co
target = Vector((26, 0, 39))
co.location = target + Vector((163, -245, 64))
co.rotation_euler = (target - co.location).to_track_quat("-Z", "Y").to_euler()
cam.type = "PERSP"
cam.lens = 44
cam.sensor_width = 36
cam.sensor_fit = "HORIZONTAL"
cam.clip_start = 0.1
cam.clip_end = 3500
scene.render.engine = "CYCLES"
scene.cycles.samples = 10
scene.cycles.use_denoising = True
scene.render.threads_mode = "FIXED"
scene.render.threads = 3
scene.render.resolution_x = 1440
scene.render.resolution_y = 795
scene.render.resolution_percentage = 100
scene.render.image_settings.file_format = "PNG"
scene.render.image_settings.color_mode = "RGBA"
scene.render.film_transparent = True
scene.view_settings.view_transform = "AgX"
scene.view_settings.look = "AgX - Medium High Contrast"
scene.render.filepath = str(BUILD / "architecture.png")
bpy.context.view_layer.update()
# Export the print-camera calibration for perspective ray integration at the stack.
proj = world_to_camera_view(scene, co, Vector((0, 0, 60)))
m = co.matrix_world.to_quaternion()
meta = {
    "origin_camera": list(co.location),
    "target": list(target),
    "right": list(m @ Vector((1, 0, 0))),
    "up": list(m @ Vector((0, 1, 0))),
    "forward": list(m @ Vector((0, 0, -1))),
    "width_m": (co.location - target).length * cam.sensor_width / cam.lens,
    "width_px": scene.render.resolution_x,
    "height_px": scene.render.resolution_y,
    "stack_lip_uv": list(proj)[:2],
}
(BUILD / "camera.json").write_text(json.dumps(meta, indent=2) + "\n")
# First opaque surface on each camera ray around the stack. The compositing
# step uses this depth before integrating the native axisymmetric solution.
deps = bpy.context.evaluated_depsgraph_get()
W = meta["width_px"]
H = meta["height_px"]
corners = [
    world_to_camera_view(scene, co, Vector((x, y, z)))
    for x in (-17, 17)
    for y in (-17, 17)
    for z in (60, 151)
]
xx = np.arange(
    max(0, math.floor(min(p.x for p in corners) * W) - 4),
    min(W, math.ceil(max(p.x for p in corners) * W) + 4),
    2,
)
yy = np.arange(
    max(0, math.floor((1 - max(p.y for p in corners)) * H) - 4),
    min(H, math.ceil((1 - min(p.y for p in corners)) * H) + 4),
    2,
)
stop = np.full((len(yy), len(xx)), 3500, dtype="f4")
right = Vector(meta["right"])
up = Vector(meta["up"])
w = meta["width_m"]
for j, py in enumerate(yy):
    for i, px in enumerate(xx):
        plane = target + right * ((px + 0.5 - W / 2) * w / W) + up * ((H / 2 - py - 0.5) * w / W)
        ray = (plane - co.location).normalized()
        hit, loc, *_ = scene.ray_cast(deps, co.location, ray, distance=3500)
        if hit:
            stop[j, i] = (loc - co.location).length
np.savez_compressed(BUILD / "occlusion.npz", x=xx, y=yy, depth=stop)
bpy.ops.render.render(write_still=True)
