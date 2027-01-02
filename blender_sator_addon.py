bl_info = {
    "name": "Sator & OmniFp Tensor Metamaterial Generator (F_p)",
    "author": "watson9898 (Sator Tensor Engine)",
    "version": (3, 1, 0),
    "blender": (3, 6, 0),
    "location": "View3D > Add > Mesh > Sator / OmniFp",
    "description": (
        "v3.1: Gera cristais D_3d (9 órbitas sobre F_p) e metamateriais universais "
        "Korobov-Galois / Plastic-rho3 / LLL OmniF_p em formas SDF, Quasicristal 6D, Gyroid TPMS, "
        "cascas comprimidas Fibonacci+Pi (fib_sphere, plastic_sphere, fib_cylinder, fib_torus) e redes SC/BCC/FCC."
    ),
    "category": "Add Mesh",
}

import math
import bpy
import bmesh
from mathutils import Vector, Matrix
from bpy.props import IntProperty, EnumProperty, FloatProperty, BoolProperty

SATOR_ORBITS = [13, 5, 19, 17, 18, 15, 17, 1, 14]


def _is_prime(n):
    if n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    i = 5
    while i * i <= n:
        if n % i == 0 or n % (i + 2) == 0:
            return False
        i += 6
    return True


def _next_prime(n):
    cand = max(5, int(n))
    while not _is_prime(cand):
        cand += 1
    return cand


def _mod_p(u, p):
    return ((u - 1) % p) + 1


def _korobov_vec(p):
    if p == 23:
        return (1, 3, 9)
    g = max(2, int(round(p ** (1.0 / 3.0))))
    while (g * g) % p <= 1 or (1 + g + (g * g) % p) % p == 0:
        g += 1
    return (1, g, (g * g) % p)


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
        v1 = _mod_p(g[(-(m - 1), -(m - 1))] + (g[(-(m - 1), -(m - 1))] - g[(-(m - 2), -(m - 2))]), p)
        v2 = _mod_p(g[(-(m - 1), m - 1)] + (g[(-(m - 1), m - 1)] - g[(-(m - 2), m - 2)]), p)
        g[(-m, -m)] = g[(m, m)] = v1
        g[(-m, m)] = g[(m, -m)] = v2
        for r in range(-(m - 1), m):
            g[(r, m)] = _mod_p(g[(r, m - 1)] + (g[(r, m - 1)] - g[(r, m - 2)]), p)
            g[(r, -m)] = _mod_p(g[(r, -(m - 1))] + (g[(r, -(m - 1))] - g[(r, -(m - 2))]), p)
        for c in range(-(m - 1), m):
            g[(-m, c)] = g[(m, -c)] = g[(c, -m)]
    return g


# =============================================================================
# OPERATOR 1: v1.0 Sator Tensor Crystal (D_3d Voxels over F_p)
# =============================================================================

class MESH_OT_add_sator_crystal(bpy.types.Operator):
    bl_idname = "mesh.add_sator_crystal"
    bl_label = "Sator Tensor Crystal (D3d · F_p)"
    bl_options = {'REGISTER', 'UNDO'}

    prime_p: IntProperty(name="Corpo Primo F_p", default=23, min=7, max=1009)
    layer_m: IntProperty(name="Camada m", default=3, min=2, max=6)
    voxel_scale: FloatProperty(name="Escala Voxel", default=0.88, min=0.2, max=1.0)
    filter_mode: EnumProperty(
        name="Filtro 3D",
        items=[
            ('PRIMES', "Apenas Primos", "Cristal de resíduos primos"),
            ('PLANES', "3 Planos Centrais", "Cruz tridimensional D_3d"),
            ('SHELL', "Casca Externa", "Apenas a superfície m"),
        ],
        default='PRIMES',
    )

    def execute(self, context):
        p = _next_prime(self.prime_p)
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
                    v = _mod_p(
                        g[(x, y)] + g[(x, z)] + g[(y, z)]
                        - g[(x, 0)] - g[(y, 0)] - g[(z, 0)] + s0,
                        p,
                    )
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


# =============================================================================
# OPERATOR 2: v2.0 OmniF_p Universal Shape-Agnostic Metamaterial (SC/BCC/FCC)
# =============================================================================

def _eval_sdf(shape, x, y, z, r):
    if shape == 'SPHERE':
        return math.sqrt(x * x + y * y + z * z) - r
    if shape == 'CYLINDER':
        return max(math.sqrt(x * x + y * y) - r * 0.85, abs(z) - r * 0.95)
    if shape == 'TORUS':
        q = math.sqrt(x * x + y * y) - r
        return math.sqrt(q * q + z * z) - r * 0.42
    if shape == 'DOME':
        rad = math.sqrt(x * x + y * y + z * z)
        ro = r * 1.15
        shell = max(rad - ro, (ro - r * 0.42) - rad)
        return max(shell, -z)
    if shape == 'CONE':
        h = r * 1.65
        zz = z + h * 0.5
        r_xy = math.sqrt(x * x + y * y)
        t = max(0.0, min(1.0, zz / h))
        return max(r_xy - r * (1.0 - t), -zz, zz - h)
    return max(abs(x), abs(y), abs(z)) - r


def _knn_edges_pure(coords, k_nn=10):
    n = len(coords)
    adj_sets = [set() for _ in range(n)]
    for i in range(n):
        pi = coords[i]
        dists = sorted(((pi - coords[j]).length_squared, j) for j in range(n) if j != i)
        for _, j in dists[:min(k_nn, n - 1)]:
            adj_sets[i].add(j)
            adj_sets[j].add(i)
    edges = []
    for i in range(n):
        for j in sorted(adj_sets[i]):
            if j > i:
                edges.append((i, j))
    return edges


def _sample_lattice_pure(shape, lattice, radius, diffeo_n):
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    ga = 2.0 * math.pi / (phi * phi)
    rho3 = ((9.0 + math.sqrt(69.0)) / 18.0) ** (1.0 / 3.0) + ((9.0 - math.sqrt(69.0)) / 18.0) ** (1.0 / 3.0)

    if shape in ('FIB_SPHERE', 'PLASTIC_SPHERE', 'FIB_CYLINDER', 'FIB_TORUS'):
        coords = []
        if shape == 'FIB_SPHERE':
            shells = max(3, int(round(radius * 1.45)))
            target = max(160, int(round(11.0 * (radius ** 3))))
            coords.append(Vector((0.0, 0.0, 0.0)))
            radii = [radius * ((s / shells) ** 0.92) for s in range(1, shells + 1)]
            wts = [r * r for r in radii]
            tot = sum(wts)
            for s_idx, r in enumerate(radii, start=1):
                ns = max(12, int(round((target - 1) * wts[s_idx - 1] / tot)))
                for i in range(ns):
                    z = 1.0 - 2.0 * (i + 0.5) / ns
                    rxy = math.sqrt(max(0.0, 1.0 - z * z))
                    th = i * ga + s_idx * ga
                    coords.append(Vector((r * rxy * math.cos(th), r * rxy * math.sin(th), r * z)))
            edges = _knn_edges_pure(coords, k_nn=10)
        elif shape == 'PLASTIC_SPHERE':
            target = max(160, int(round(11.0 * (radius ** 3))))
            for i in range(target):
                r = radius * (((i + 0.5) / target) ** (1.0 / 3.0))
                z = 1.0 - 2.0 * (((i + 0.5) / rho3) % 1.0)
                rxy = math.sqrt(max(0.0, 1.0 - z * z))
                th = 2.0 * math.pi * (((i + 0.5) / (rho3 * rho3)) % 1.0)
                coords.append(Vector((r * rxy * math.cos(th), r * rxy * math.sin(th), r * z)))
            edges = _knn_edges_pure(coords, k_nn=10)
        elif shape == 'FIB_CYLINDER':
            rad, hh = radius * 0.85, radius * 0.95
            layers = max(5, int(round(2.0 * hh * 1.15)))
            per_layer = max(24, int(round(4.0 * rad * rad)))
            for l_idx in range(layers):
                z = -hh + (2.0 * hh * l_idx) / max(1, layers - 1)
                twist = l_idx * ga
                for i in range(per_layer):
                    r = rad * math.sqrt((i + 0.5) / per_layer)
                    th = i * ga + twist
                    coords.append(Vector((r * math.cos(th), r * math.sin(th), z)))
            edges = _knn_edges_pure(coords, k_nn=10)
        else:  # FIB_TORUS equal-area Jacobian
            major, minor = radius, radius * 0.42
            n_pts = max(160, int(round(18.0 * major * minor)))
            ratio = min(0.95, minor / max(major, 1e-9))
            for i in range(n_pts):
                u = 2.0 * math.pi * ((i / phi) % 1.0)
                t = 2.0 * math.pi * ((i + 0.5) / n_pts)
                v = t
                for _ in range(8):
                    v -= (v + ratio * math.sin(v) - t) / (1.0 + ratio * math.cos(v))
                coords.append(Vector(((major + minor * math.cos(v)) * math.cos(u), (major + minor * math.cos(v)) * math.sin(u), minor * math.sin(v))))
            edges = _knn_edges_pure(coords, k_nn=6)
        scale = max(0.4, radius / 4.0)
        idxs = [(int(round(c.x / scale)), int(round(c.y / scale)), int(round(c.z / scale))) for c in coords]
        return coords, idxs, edges

    if shape == 'DIFFEO_SPHERE':
        m = max(1, diffeo_n // 2)
        coords, idxs = [], []
        for u in range(-m, m + 1):
            for v in range(-m, m + 1):
                for w in range(-m, m + 1):
                    x, y, z = u / m, v / m, w / m
                    sx = x * math.sqrt(max(0.0, 1.0 - 0.5 * y * y - 0.5 * z * z + (y * y * z * z) / 3.0))
                    sy = y * math.sqrt(max(0.0, 1.0 - 0.5 * z * z - 0.5 * x * x + (z * z * x * x) / 3.0))
                    sz = z * math.sqrt(max(0.0, 1.0 - 0.5 * x * x - 0.5 * y * y + (x * x * y * y) / 3.0))
                    coords.append(Vector((sx * radius, sy * radius, sz * radius)))
                    idxs.append((u, v, w))
        nn_steps = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    else:
        if lattice == 'SC':
            b = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
            nn_steps = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
            lim = int(math.ceil(radius * 1.45)) + 1
        elif lattice == 'BCC':
            b = ((-0.5, 0.5, 0.5), (0.5, -0.5, 0.5), (0.5, 0.5, -0.5))
            nn_steps = [
                (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0),
                (0, 0, 1), (0, 0, -1), (1, 1, 1), (-1, -1, -1),
            ]
            lim = int(math.ceil(radius * 2.2)) + 2
        else:  # FCC
            b = ((0.0, 0.5, 0.5), (0.5, 0.0, 0.5), (0.5, 0.5, 0.0))
            nn_steps = [
                (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1),
                (1, -1, 0), (-1, 1, 0), (0, 1, -1), (0, -1, 1), (1, 0, -1), (-1, 0, 1),
            ]
            lim = int(math.ceil(radius * 2.2)) + 2

        coords, idxs = [], []
        for u in range(-lim, lim + 1):
            for v in range(-lim, lim + 1):
                for w in range(-lim, lim + 1):
                    px = b[0][0] * u + b[0][1] * v + b[0][2] * w
                    py = b[1][0] * u + b[1][1] * v + b[1][2] * w
                    pz = b[2][0] * u + b[2][1] * v + b[2][2] * w
                    if _eval_sdf(shape, px, py, pz, radius) <= 1e-6:
                        coords.append(Vector((px, py, pz)))
                        idxs.append((u, v, w))

    lookup = {key: i for i, key in enumerate(idxs)}
    edges = []
    for i, (u, v, w) in enumerate(idxs):
        for du, dv, dw in nn_steps:
            j = lookup.get((u + du, v + dv, w + dw))
            if j is not None and j > i:
                edges.append((i, j))
    return coords, idxs, edges


class MESH_OT_add_omni_metamaterial(bpy.types.Operator):
    bl_idname = "mesh.add_omni_metamaterial"
    bl_label = "OmniF_p Universal Metamaterial (v3.0)"
    bl_options = {'REGISTER', 'UNDO'}

    shape: EnumProperty(
        name="Forma Geométrica",
        items=[
            ('SPHERE', "Esfera (SDF)", "Esfera sólida com rede cristalina"),
            ('FIB_SPHERE', "Esfera Fib+Pi Comprimida", "Cascas áureas comprimidas sem staircasing"),
            ('PLASTIC_SPHERE', "Esfera Volumétrica Plastic-rho3", "Compressão cúbica 3D pela Constante Plástica"),
            ('FIB_CYLINDER', "Cilindro Vogel Fib+Pi", "Espiral de Vogel comprimida com torção áurea"),
            ('CYLINDER', "Cilindro (SDF)", "Cilindro estrutural"),
            ('TORUS', "Toro (SDF)", "Anel toroidal"),
            ('FIB_TORUS', "Toro Equal-Area Jacobiano", "Toro Fibonacci+Pi com área uniforme exata"),
            ('DOME', "Domo Oco (SDF)", "Casca hemisférica"),
            ('CONE', "Cone (SDF)", "Cone estrutural"),
            ('CUBE', "Cubo (SDF)", "Cubo de referência"),
            ('DIFFEO_SPHERE', "Esfera Difeomórfica", "Mapeamento analítico Cube-to-Sphere"),
        ],
        default='SPHERE',
    )
    lattice: EnumProperty(
        name="Rede de Bravais",
        items=[
            ('SC', "SC (Z=6)", "Cúbica Simples"),
            ('BCC', "BCC (Z=8)", "Cúbica de Corpo Centrado"),
            ('FCC', "FCC (Z=12)", "Cúbica de Face Centrada"),
        ],
        default='FCC',
    )
    prime_p: IntProperty(name="Corpo Primo F_p", default=23, min=7, max=1009)
    k_classes: IntProperty(name="Classes de Fortalecimento (k)", default=5, min=2, max=12)
    radius: FloatProperty(name="Raio / Escala", default=3.0, min=1.5, max=6.5)
    diffeo_n: IntProperty(name="Ordem Difeomorfismo n", default=7, min=3, max=11)
    strut_min: FloatProperty(name="Raio Haste Mín.", default=0.055, min=0.01, max=0.3)
    strut_max: FloatProperty(name="Raio Haste Máx.", default=0.12, min=0.02, max=0.4)
    solid_struts: BoolProperty(name="Gerar Hastes Sólidas 3D", default=True)

    def execute(self, context):
        p = _next_prime(self.prime_p)
        a0, a1, a2 = _korobov_vec(p)
        coords, idxs, edges = _sample_lattice_pure(
            self.shape, self.lattice, self.radius, self.diffeo_n
        )
        classes = [
            ((a0 * u + a1 * v + a2 * w + (13 % p)) % p) % self.k_classes
            for (u, v, w) in idxs
        ]

        mesh = bpy.data.meshes.new(f"OmniF{p}_{self.shape}_{self.lattice}")
        obj = bpy.data.objects.new(mesh.name, mesh)
        context.collection.objects.link(obj)
        context.view_layer.objects.active = obj

        bm = bmesh.new()
        if not self.solid_struts:
            bverts = [bm.verts.new(c) for c in coords]
            for i, j in edges:
                bm.edges.new((bverts[i], bverts[j]))
        else:
            denom = max(1, self.k_classes - 1)
            z_axis = Vector((0.0, 0.0, 1.0))
            for i, j in edges:
                p0, p1 = coords[i], coords[j]
                vec = p1 - p0
                length = vec.length
                if length < 1e-6:
                    continue
                t = 0.5 * (classes[i] + classes[j]) / denom
                rad = self.strut_min + (self.strut_max - self.strut_min) * t
                rot = z_axis.rotation_difference(vec.normalized()).to_matrix().to_4x4()
                mat = Matrix.Translation((p0 + p1) * 0.5) @ rot
                bmesh.ops.create_cone(
                    bm,
                    cap_ends=True,
                    cap_tris=False,
                    segments=6,
                    radius1=rad,
                    radius2=rad,
                    depth=length,
                    matrix=mat,
                )

        bm.to_mesh(mesh)
        bm.free()
        return {'FINISHED'}


def menu_func(self, context):
    self.layout.operator(MESH_OT_add_sator_crystal.bl_idname, icon='MESH_GRID')
    self.layout.operator(MESH_OT_add_omni_metamaterial.bl_idname, icon='MESH_ICOSPHERE')


def register():
    bpy.utils.register_class(MESH_OT_add_sator_crystal)
    bpy.utils.register_class(MESH_OT_add_omni_metamaterial)
    bpy.types.VIEW3D_MT_mesh_add.append(menu_func)


def unregister():
    bpy.types.VIEW3D_MT_mesh_add.remove(menu_func)
    bpy.utils.unregister_class(MESH_OT_add_omni_metamaterial)
    bpy.utils.unregister_class(MESH_OT_add_sator_crystal)


if __name__ == "__main__":
    register()
