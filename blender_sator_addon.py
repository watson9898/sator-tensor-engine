bl_info = {
    "name": "Sator Tensor Crystal Generator (F_p)",
    "author": "watson9898 (Sator Tensor Engine)",
    "version": (1, 0, 0),
    "blender": (3, 6, 0),
    "location": "View3D > Add > Mesh > Sator Tensor Crystal",
    "description": "Gera cristais procedurais 3D com simetria cristalográfica D_3d a partir de 9 sementes em F_p",
    "category": "Add Mesh",
}

import bpy
import bmesh
from bpy.props import IntProperty, EnumProperty, FloatProperty

SATOR_ORBITS = [13, 5, 19, 17, 18, 15, 17, 1, 14]


def _is_prime(n):
    if n < 2: return False
    if n in (2, 3): return True
    if n % 2 == 0 or n % 3 == 0: return False
    i = 5
    while i * i <= n:
        if n % i == 0 or n % (i + 2) == 0: return False
        i += 6
    return True


def _mod_p(u, p):
    return ((u - 1) % p) + 1


def _build_grid(p, target_m):
    o = [_mod_p(x, p) for x in SATOR_ORBITS]
    seed = [
        [o[4], o[7], o[2], o[8], o[6]],
        [o[7], o[3], o[1], o[5], o[8]],
        [o[2], o[1], o[0], o[1], o[2]],
        [o[8], o[5], o[1], o[3], o[7]],
        [o[6], o[8], o[2], o[7], o[4]],
    ]
    g = {(r - 2, c - 2): seed[r][c] for r in range(5) for c in range(5)}
    for m in range(3, target_m + 1):
        v1 = _mod_p(g[(-(m-1), -(m-1))] + (g[(-(m-1), -(m-1))] - g[(-(m-2), -(m-2))]), p)
        v2 = _mod_p(g[(-(m-1), m-1)] + (g[(-(m-1), m-1)] - g[(-(m-2), m-2)]), p)
        g[(-m, -m)] = g[(m, m)] = v1
        g[(-m, m)] = g[(m, -m)] = v2
        for r in range(-(m - 1), m):
            g[(r, m)] = _mod_p(g[(r, m-1)] + (g[(r, m-1)] - g[(r, m-2)]), p)
            g[(r, -m)] = _mod_p(g[(r, -(m-1))] + (g[(r, -(m-1))] - g[(r, -(m-2))]), p)
        for c in range(-(m - 1), m):
            g[(-m, c)] = g[(m, -c)] = g[(c, -m)]
    return g


class MESH_OT_add_sator_crystal(bpy.types.Operator):
    bl_idname = "mesh.add_sator_crystal"
    bl_label = "Sator Tensor Crystal (D3d)"
    bl_options = {'REGISTER', 'UNDO'}

    prime_p: IntProperty(name="Corpo Primo F_p", default=23, min=7, max=47)
    layer_m: IntProperty(name="Camada m", default=3, min=2, max=6)
    voxel_scale: FloatProperty(name="Escala Voxel", default=0.88, min=0.2, max=1.0)
    filter_mode: EnumProperty(
        name="Filtro 3D",
        items=[
            ('PRIMES', "Apenas Primos", "Cristal de números primos"),
            ('PLANES', "3 Planos Centrais", "Cruz tridimensional D_3d"),
            ('SHELL', "Casca Externa", "Apenas a superfície m"),
        ],
        default='PRIMES'
    )

    def execute(self, context):
        p = self.prime_p
        m = self.layer_m
        g = _build_grid(p, m)
        s0 = g[(0, 0)]

        mesh = bpy.data.meshes.new(f"SatorCrystal_F{p}_m{m}")
        obj = bpy.data.objects.new(mesh.name, mesh)
        context.collection.objects.link(obj)
        context.view_layer.objects.active = obj

        bm = bmesh.new()
        for x in range(-m, m + 1):
            for y in range(-m, m + 1):
                for z in range(-m, m + 1):
                    v = _mod_p(g[(x, y)] + g[(x, z)] + g[(y, z)] - g[(x, 0)] - g[(y, 0)] - g[(z, 0)] + s0, p)
                    if self.filter_mode == 'PRIMES' and not _is_prime(v):
                        continue
                    if self.filter_mode == 'PLANES' and not (x == 0 or y == 0 or z == 0):
                        continue
                    if self.filter_mode == 'SHELL' and max(abs(x), abs(y), abs(z)) != m:
                        continue
                    ret = bmesh.ops.create_cube(bm, size=self.voxel_scale)
                    bmesh.ops.translate(bm, vec=(x, y, z), verts=ret['verts'])

        bm.to_mesh(mesh)
        bm.free()
        return {'FINISHED'}


def menu_func(self, context):
    self.layout.operator(MESH_OT_add_sator_crystal.bl_idname, icon='MESH_GRID')


def register():
    bpy.utils.register_class(MESH_OT_add_sator_crystal)
    bpy.types.VIEW3D_MT_mesh_add.append(menu_func)


def unregister():
    bpy.types.VIEW3D_MT_mesh_add.remove(menu_func)
    bpy.utils.unregister_class(MESH_OT_add_sator_crystal)


if __name__ == "__main__":
    register()
