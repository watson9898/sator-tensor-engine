"""
Sator Tensor Engine Pro — Motor Unificado da Skill (Zero Dependências)
Suporta: svg, obj (+mtl), terrain (.obj contínuo), stl (3D print), wav (áudio), sign (anti-fraude).
"""

from __future__ import annotations
import argparse
import colorsys
import hashlib
import json
import math
import os
import struct
import wave
from typing import Dict, List, Tuple

SATOR_ORBITS_23 = [13, 5, 19, 17, 18, 15, 17, 1, 14]


def is_prime(n: int) -> bool:
    if n < 2: return False
    if n in (2, 3): return True
    if n % 2 == 0 or n % 3 == 0: return False
    i = 5
    while i * i <= n:
        if n % i == 0 or n % (i + 2) == 0: return False
        i += 6
    return True


def mod_p(u: int, p: int) -> int:
    return ((u - 1) % p) + 1


def orbits_from_key(key: str, p: int = 23) -> List[int]:
    if not is_prime(p) or p < 5:
        raise ValueError(f"prime must be a prime >= 5, got {p}")
    if key == "PompeiiSator" and p == 23:
        return list(SATOR_ORBITS_23)
    digest = hashlib.sha256(key.encode("utf-8")).digest()
    o = [mod_p(digest[i] + 1, p) for i in range(9)]
    if (o[2] - o[1]) % p == 0: o[2] = mod_p(o[2] + 1, p)
    if (o[4] - o[3]) % p == 0: o[4] = mod_p(o[4] + 1, p)
    if (o[6] - o[5]) % p == 0: o[6] = mod_p(o[6] + 1, p)
    return o


def rgb_for_state(v: int, p: int) -> Tuple[float, float, float]:
    hue = (((v / p) * 0.72) + 0.45) % 1.0
    r, g, b = colorsys.hls_to_rgb(hue, 0.48, 0.78)
    return (round(r, 4), round(g, 4), round(b, 4))


class SatorEngine:
    def __init__(self, orbits: List[int], p: int = 23):
        if not is_prime(p) or p < 5:
            raise ValueError(f"prime must be a prime >= 5, got {p}")
        if len(orbits) != 9:
            raise ValueError(f"orbits must have length 9, got {len(orbits)}")
        self.p = p
        self.orbits = [mod_p(x, p) for x in orbits]
        o = self.orbits
        seed = [
            [o[4], o[7], o[2], o[8], o[6]],
            [o[7], o[3], o[1], o[5], o[8]],
            [o[2], o[1], o[0], o[1], o[2]],
            [o[8], o[5], o[1], o[3], o[7]],
            [o[6], o[8], o[2], o[7], o[4]],
        ]
        self.grid: Dict[Tuple[int, int], int] = {(r - 2, c - 2): seed[r][c] for r in range(5) for c in range(5)}
        self.max_m = 2

    @property
    def center(self) -> int:
        return self.grid[(0, 0)]

    @property
    def universal_invariant(self) -> int:
        return self.center + self.p * (self.p + 1)

    def expand_to(self, target_m: int) -> None:
        if target_m <= self.max_m: return
        p = self.p
        for m in range(self.max_m + 1, target_m + 1):
            v1 = mod_p(self.grid[(-(m-1), -(m-1))] + (self.grid[(-(m-1), -(m-1))] - self.grid[(-(m-2), -(m-2))]), p)
            v2 = mod_p(self.grid[(-(m-1), m-1)] + (self.grid[(-(m-1), m-1)] - self.grid[(-(m-2), m-2)]), p)
            self.grid[(-m, -m)] = self.grid[(m, m)] = v1
            self.grid[(-m, m)] = self.grid[(m, -m)] = v2
            for r in range(-(m - 1), m):
                self.grid[(r, m)] = mod_p(self.grid[(r, m-1)] + (self.grid[(r, m-1)] - self.grid[(r, m-2)]), p)
                self.grid[(r, -m)] = mod_p(self.grid[(r, -(m-1))] + (self.grid[(r, -(m-1))] - self.grid[(r, -(m-2))]), p)
            for c in range(-(m - 1), m):
                self.grid[(-m, c)] = self.grid[(m, -c)] = self.grid[(c, -m)]
        self.max_m = target_m

    def get_2d(self, r: int, c: int) -> int:
        m = max(abs(r), abs(c))
        if m > self.max_m: self.expand_to(m)
        return self.grid[(r, c)]

    def get_3d(self, x: int, y: int, z: int) -> int:
        m = max(abs(x), abs(y), abs(z))
        if m > self.max_m: self.expand_to(m)
        return mod_p(self.get_2d(x, y) + self.get_2d(x, z) + self.get_2d(y, z) - self.get_2d(x, 0) - self.get_2d(y, 0) - self.get_2d(z, 0) + self.center, self.p)

    def collect_voxels(self, m: int, mode: str) -> List[Tuple[int, int, int, int]]:
        self.expand_to(m)
        out = []
        for x in range(-m, m + 1):
            for y in range(-m, m + 1):
                for z in range(-m, m + 1):
                    v = self.get_3d(x, y, z)
                    if mode == "primes" and not is_prime(v): continue
                    if mode == "planes" and not (x == 0 or y == 0 or z == 0): continue
                    if mode == "shell" and max(abs(x), abs(y), abs(z)) != m: continue
                    out.append((x, y, z, v))
        return out

    def export_svg(self, m: int, path: str, style: str = "mosaic", size: int = 800) -> None:
        self.expand_to(m)
        order = 2 * m + 1
        cell = size / order
        els = []
        for r in range(-m, m + 1):
            for c in range(-m, m + 1):
                v = self.get_2d(r, c)
                hue = int(((v / self.p) * 240 + 170) % 360)
                lit = int(24 + (v / self.p) * 38)
                col = f"hsl({hue},76%,{lit}%)"
                x, y = (c + m) * cell, (r + m) * cell
                cx, cy = x + cell / 2, y + cell / 2
                if style == "mandala":
                    rad = (cell * 0.46) * (0.35 + 0.65 * (v / self.p))
                    els.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{rad:.1f}" fill="{col}"/>')
                elif style == "rings":
                    els.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{cell*0.38:.1f}" fill="none" stroke="{col}" stroke-width="{cell*0.14:.1f}"/>')
                else:
                    els.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{cell-0.5:.1f}" height="{cell-0.5:.1f}" fill="{col}"/>')
        svg = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {size} {size}" width="{size}" height="{size}"><rect width="100%" height="100%" fill="#070a10"/>{"".join(els)}</svg>'
        with open(path, "w", encoding="utf-8") as f:
            f.write(svg)

    def export_obj_mtl(self, m: int, base_path: str, mode: str = "primes") -> int:
        voxels = self.collect_voxels(m, mode)
        obj_p = base_path if base_path.endswith(".obj") else base_path + ".obj"
        mtl_p = obj_p[:-4] + ".mtl"
        with open(mtl_p, "w", encoding="utf-8") as mf:
            for st in range(1, self.p + 1):
                r, g, b = rgb_for_state(st, self.p)
                mf.write(f"newmtl state_{st}\nKd {r} {g} {b}\n\n")
        s = 0.44
        cv = [(-s,-s,-s),(s,-s,-s),(s,s,-s),(-s,s,-s),(-s,-s,s),(s,-s,s),(s,s,s),(-s,s,s)]
        cf = [(0,1,2,3),(4,7,6,5),(0,4,5,1),(2,6,7,3),(0,3,7,4),(1,5,6,2)]
        with open(obj_p, "w", encoding="utf-8") as of:
            of.write(f"mtllib {os.path.basename(mtl_p)}\n")
            off = 1
            for x, y, z, v in voxels:
                of.write(f"usemtl state_{v}\n")
                for vx, vy, vz in cv: of.write(f"v {x+vx:.3f} {y+vy:.3f} {z+vz:.3f}\n")
                for a, b, c, d in cf: of.write(f"f {off+a} {off+b} {off+c} {off+d}\n")
                off += 8
        return len(voxels)

    def export_terrain_obj(self, m: int, path: str) -> Tuple[int, int]:
        self.expand_to(m)
        order = 2 * m + 1
        verts, faces = [], []
        for r in range(-m, m + 1):
            for c in range(-m, m + 1):
                verts.append(f"v {c:.2f} {self.get_2d(r, c) * 0.25:.3f} {r:.2f}")
        for r in range(order - 1):
            for c in range(order - 1):
                i0 = r * order + c + 1
                faces.append(f"f {i0} {i0+order} {i0+1}")
                faces.append(f"f {i0+1} {i0+order} {i0+order+1}")
        with open(path, "w", encoding="utf-8") as f:
            f.write("\n".join(verts) + "\n" + "\n".join(faces) + "\n")
        return len(verts), len(faces)

    def export_stl(self, m: int, path: str, mode: str = "primes") -> int:
        voxels = self.collect_voxels(m, mode)
        s = 0.48
        cv = [(-s,-s,-s),(s,-s,-s),(s,s,-s),(-s,s,-s),(-s,-s,s),(s,-s,s),(s,s,s),(-s,s,s)]
        tris = [(0,1,2),(0,2,3),(4,7,6),(4,6,5),(0,4,5),(0,5,1),(2,6,7),(2,7,3),(0,3,7),(0,7,4),(1,5,6),(1,6,2)]
        with open(path, "w", encoding="utf-8") as f:
            f.write(f"solid sator_F{self.p}\n")
            for x, y, z, _ in voxels:
                for a, b, c in tris:
                    va, vb, vc = cv[a], cv[b], cv[c]
                    ux, uy, uz = vb[0] - va[0], vb[1] - va[1], vb[2] - va[2]
                    vx, vy, vz = vc[0] - va[0], vc[1] - va[1], vc[2] - va[2]
                    nx, ny, nz = uy * vz - uz * vy, uz * vx - ux * vz, ux * vy - uy * vx
                    nlen = math.sqrt(nx * nx + ny * ny + nz * nz) or 1.0
                    f.write(f"facet normal {nx/nlen:.6f} {ny/nlen:.6f} {nz/nlen:.6f}\n  outer loop\n")
                    for idx in (a, b, c):
                        f.write(f"    vertex {x+cv[idx][0]:.3f} {y+cv[idx][1]:.3f} {z+cv[idx][2]:.3f}\n")
                    f.write("  endloop\nendfacet\n")
            f.write(f"endsolid sator_F{self.p}\n")
        return len(voxels)

    def export_wav(self, path: str) -> float:
        self.expand_to(7)
        scale = [146.83,174.61,196.0,220.0,261.63,293.66,349.23,392.0,440.0,523.25,587.33,698.46,783.99,880.0,1046.5]
        sr, dur = 22050, 0.28
        seq = [self.get_2d(0, k) for k in range(-7, 8)] + [self.get_2d(k, k) for k in range(-7, 8)] + [self.get_2d(k, -k) for k in range(-7, 8)]
        samples = []
        for val in seq:
            freq, bass = scale[val % len(scale)], scale[val % 5] / 2.0
            for i in range(int(sr * dur)):
                t = i / sr
                env = min(1.0, t / 0.02) * math.exp(-3.2 * t / dur)
                w = (0.55 * math.sin(2*math.pi*freq*t) + 0.22 * math.sin(4*math.pi*freq*t) + 0.23 * math.sin(2*math.pi*bass*t)) * env
                samples.append(int(max(-1.0, min(1.0, w)) * 28000))
        with wave.open(path, "w") as wf:
            wf.setnchannels(1); wf.setsampwidth(2); wf.setframerate(sr)
            wf.writeframes(struct.pack(f"<{len(samples)}h", *samples))
        return round(len(samples) / sr, 1)


def main():
    p = argparse.ArgumentParser(description="Sator Tensor Engine Pro CLI (v2.2 — D_3d + OmniFp)")
    sub = p.add_subparsers(dest="cmd", required=True)
    for name in ("svg", "obj", "terrain", "stl", "wav", "sign"):
        sp = sub.add_parser(name)
        sp.add_argument("--key", default="PompeiiSator")
        sp.add_argument("--text", default="")
        sp.add_argument("--prime", type=int, default=23)
        sp.add_argument("--layer", type=int, default=4)
        sp.add_argument("--style", default="mosaic")
        sp.add_argument("--mode", default="primes")
        sp.add_argument("--out", default="output")

    sp_omni = sub.add_parser(
        "omni",
        help="Universal Shape-Agnostic OmniF23 v2.0 engine (audit|scale|stl|xyz|poscar|obj)",
    )
    sp_omni.add_argument("omni_args", nargs=argparse.REMAINDER, help="Arguments passed to omni_f23_engine.py")

    args = p.parse_args()
    if args.cmd == "omni":
        import sys
        script_dir = os.path.dirname(os.path.abspath(__file__))
        if script_dir not in sys.path:
            sys.path.insert(0, script_dir)
        import omni_f23_engine
        sys.argv = ["omni_f23_engine.py"] + list(args.omni_args)
        omni_f23_engine.main()
        return

    seed_key = args.text if args.cmd == "sign" and args.text else args.key
    orbs = orbits_from_key(seed_key, args.prime)
    eng = SatorEngine(orbs, args.prime)

    if args.cmd == "svg":
        eng.export_svg(args.layer, args.out, args.style)
        print(f"SVG salvo em {args.out} | Órbitas={orbs} | Σ={eng.universal_invariant}")
    elif args.cmd == "obj":
        n = eng.export_obj_mtl(args.layer, args.out, args.mode)
        print(f"OBJ+MTL salvo ({n} voxels) em {args.out}")
    elif args.cmd == "terrain":
        nv, nf = eng.export_terrain_obj(args.layer, args.out)
        print(f"Terreno 3D salvo ({nv} vértices, {nf} triângulos) em {args.out}")
    elif args.cmd == "stl":
        n = eng.export_stl(args.layer, args.out, args.mode)
        print(f"STL salvo ({n} voxels) em {args.out}")
    elif args.cmd == "wav":
        dur = eng.export_wav(args.out)
        print(f"WAV salvo ({dur}s) em {args.out}")
    elif args.cmd == "sign":
        print(json.dumps({"prime": args.prime, "orbits": orbs, "center": eng.center, "universal_invariant": eng.universal_invariant}, indent=2))


if __name__ == "__main__":
    main()
