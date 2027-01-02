"""
blender_render_showcase.py — Blender 5.2+ Headless Studio Photorealistic Renderer & 360° MP4 Turntable.
Usage:
  blender -b --factory-startup --python-exit-code 1 -P scripts/blender_render_showcase.py -- <stl_dir> <out_img> <out_mp4>
"""

import math
import os
import subprocess
import sys
import tempfile
import bpy
from mathutils import Vector

argv = sys.argv
args = argv[argv.index("--") + 1 :] if "--" in argv else []
stl_dir = args[0] if len(args) > 0 else "."
out_hero = args[1] if len(args) > 1 else "v31_blender_studio_hero.png"
out_mp4 = args[2] if len(args) > 2 else "v31_blender_360_turntable.mp4"

# Clear default scene
bpy.ops.wm.read_factory_settings(use_empty=True)
scene = bpy.context.scene
scene.render.engine = "BLENDER_EEVEE"
scene.render.resolution_x = 1600
scene.render.resolution_y = 900
scene.render.resolution_percentage = 100
scene.render.image_settings.file_format = "PNG"
scene.view_settings.view_transform = "AgX"

# Dark studio world
world = bpy.data.worlds.new("StudioWorld")
scene.world = world
wn = world.node_tree.nodes
bg = next((n for n in wn if n.type == "BACKGROUND"), None)
if bg:
    bg.inputs["Color"].default_value = (0.012, 0.018, 0.032, 1.0)
    bg.inputs["Strength"].default_value = 0.8


def make_pbr_material(name: str, base_rgba, metallic: float, roughness: float):
    mat = bpy.data.materials.new(name)
    bsdf = next(n for n in mat.node_tree.nodes if n.type == "BSDF_PRINCIPLED")
    bsdf.inputs["Base Color"].default_value = base_rgba
    bsdf.inputs["Metallic"].default_value = metallic
    bsdf.inputs["Roughness"].default_value = roughness
    return mat


# Studio floor plane
bpy.ops.mesh.primitive_plane_add(size=80.0, location=(0.0, 0.0, 0.0))
floor = bpy.context.active_object
floor.name = "StudioFloor"
floor.data.materials.append(make_pbr_material("DarkSlate", (0.018, 0.024, 0.038, 1.0), 0.15, 0.32))

# 3-Point Studio Area Lights
def add_area_light(name, loc, rot_deg, energy, size, color):
    ldata = bpy.data.lights.new(name, type="AREA")
    ldata.energy = energy
    ldata.size = size
    ldata.color = color
    lobj = bpy.data.objects.new(name, ldata)
    scene.collection.objects.link(lobj)
    lobj.location = loc
    lobj.rotation_euler = tuple(math.radians(a) for a in rot_deg)
    return lobj


add_area_light("KeyLight", (9.0, -9.0, 10.5), (52, 0, 42), 1800.0, 6.0, (1.0, 0.96, 0.90))
add_area_light("FillLight", (-10.0, -6.0, 6.5), (65, 0, -55), 850.0, 7.0, (0.72, 0.86, 1.0))
add_area_light("RimLight", (0.0, 10.0, 7.5), (122, 0, 180), 1400.0, 5.5, (0.55, 0.85, 1.0))

# Import the 4 flagship STL metamaterials in a sleek showcase line
parts_spec = [
    ("fib_cylinder.stl", (-3.9, 0.0, 0.0), make_pbr_material("AnodizedGold", (0.90, 0.66, 0.24, 1.0), 0.92, 0.22)),
    ("icosa_qc.stl", (-1.3, 0.0, 0.0), make_pbr_material("SapphireTitanium", (0.20, 0.68, 0.95, 1.0), 0.88, 0.20)),
    ("gyroid.stl", (1.3, 0.0, 0.0), make_pbr_material("EmeraldChrome", (0.18, 0.82, 0.56, 1.0), 0.85, 0.24)),
    ("sphere_FCC.stl", (3.9, 0.0, 0.0), make_pbr_material("BrushedSteel", (0.78, 0.82, 0.88, 1.0), 0.95, 0.22)),
]

turntable_root = bpy.data.objects.new("TurntableRoot", None)
scene.collection.objects.link(turntable_root)
turntable_root.location = (0.0, 0.0, 0.0)

loaded = []
for fname, pos, mat in parts_spec:
    fpath = os.path.join(stl_dir, fname)
    if not os.path.isfile(fpath):
        continue
    bpy.ops.wm.stl_import(filepath=fpath)
    ob = bpy.context.active_object
    ob.name = fname[:-4]
    # Normalize each object to max dimension = 2.15 m and sit on z = 0
    bpy.context.view_layer.update()
    dims = ob.dimensions
    max_d = max(dims.x, dims.y, dims.z, 1e-6)
    s = 2.15 / max_d
    ob.scale = (s, s, s)
    bpy.context.view_layer.update()
    bpy.ops.object.transform_apply(location=False, rotation=False, scale=True)
    bbox = [ob.matrix_world @ Vector(corner) for corner in ob.bound_box]
    cx = 0.5 * (min(v.x for v in bbox) + max(v.x for v in bbox))
    cy = 0.5 * (min(v.y for v in bbox) + max(v.y for v in bbox))
    min_z = min(v.z for v in bbox)
    ob.location = (pos[0] - cx, pos[1] - cy, -min_z + 0.02)
    ob.data.materials.clear()
    ob.data.materials.append(mat)
    # Smooth shading via polygon flag
    for poly in ob.data.polygons:
        poly.use_smooth = True
    ob.parent = turntable_root
    loaded.append(ob.name)

# Camera framing all 4 showcase parts with generous studio margins
cam_data = bpy.data.cameras.new("StudioCam")
cam_data.lens = 38.0
cam_obj = bpy.data.objects.new("StudioCam", cam_data)
scene.collection.objects.link(cam_obj)
cam_obj.location = (0.0, -13.6, 4.1)
direction = Vector((0.0, 0.0, 1.05)) - cam_obj.location
cam_obj.rotation_euler = direction.to_track_quat("-Z", "Y").to_euler()
scene.camera = cam_obj

# 1. Render 1600x900 Photorealistic Studio Hero Still
scene.render.filepath = out_hero
bpy.ops.render.render(write_still=True)
print(f"[OK] Rendered hero still: {out_hero} (parts={loaded})")

# 2. Render 60-frame 360-degree Turntable Video (1280x720, 20 fps -> 3s smooth loop)
scene.render.resolution_x = 1280
scene.render.resolution_y = 720
n_frames = 60
with tempfile.TemporaryDirectory(prefix="blender_tt_") as tmp:
    for fr in range(n_frames):
        ang = (2.0 * math.pi * fr) / n_frames
        cam_obj.location = (13.6 * math.sin(ang), -13.6 * math.cos(ang), 4.0 + 0.45 * math.sin(2.0 * ang))
        d = Vector((0.0, 0.0, 1.05)) - cam_obj.location
        cam_obj.rotation_euler = d.to_track_quat("-Z", "Y").to_euler()
        scene.render.filepath = os.path.join(tmp, f"tt_{fr:03d}.png")
        bpy.ops.render.render(write_still=True)

    subprocess.run(
        [
            "ffmpeg", "-y", "-framerate", "20",
            "-i", os.path.join(tmp, "tt_%03d.png"),
            "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "19",
            out_mp4,
        ],
        check=True,
        capture_output=True,
    )
print(f"[OK] Rendered 360 turntable MP4: {out_mp4}")
