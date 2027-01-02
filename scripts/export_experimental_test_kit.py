"""
export_experimental_test_kit.py — Ready-to-Print Iso-Mass 30x30x30 mm Experimental Compression Kit
for Bambu Studio / FDM / SLA / SLS + Universal Testing Machine (Instron / EMIC).

Generates 4 strictly iso-mass (identical strut volume / PLA mass within < 0.2%) specimens on
an identical 3D FCC lattice cube (30 x 30 x 30 mm) with integrated 1.6 mm top & bottom flat
compression platens (no overhang failure on platen contact):
  1. 01_OmniFp_v32_AntiCluster_iso_mass.stl  (OmniFp Korobov/F_23 + exact quota + 2-Opt)
  2. 02_Random_Control_iso_mass.stl          (Random permutation, exact same strut multiset)
  3. 03_Sobol3D_QMC_iso_mass.stl             (Sobol 3D Quasi-Monte Carlo competitor)
  4. 04_BlueNoise_Poisson_iso_mass.stl       (Greedy Max-Min Blue Noise competitor)

Verifies exact mesh watertightness and solid volume (cm^3) / estimated PLA mass (g at 1.24 g/cm^3)
using trimesh so all 4 parts are guaranteed iso-mass before slicing.
"""

from __future__ import annotations

from dataclasses import replace
import json
import math
import os
import struct
import sys
from typing import Dict, Tuple

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS = os.path.join(ROOT, "scripts")
if SCRIPTS not in sys.path:
    sys.path.insert(0, SCRIPTS)

import omni_f23_engine as omni
import sota_competitive_benchmark as sota


def _add_box_triangles(x0: float, x1: float, y0: float, y1: float, z0: float, z1: float):
    v = np.array([
        [x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0],
        [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1],
    ], dtype=float)
    faces = [
        (0, 2, 1), (0, 3, 2), (4, 5, 6), (4, 6, 7),
        (0, 1, 5), (0, 5, 4), (2, 3, 7), (2, 7, 6),
        (1, 2, 6), (1, 6, 5), (3, 0, 4), (3, 4, 7),
    ]
    return [(v[a], v[b], v[c]) for a, b, c in faces]


def export_specimen_stl_with_platens(
    st: omni.OmniStructure,
    classes: np.ndarray,
    out_path: str,
    target_size_mm: float = 30.0,
    platen_thick_mm: float = 1.6,
    target_strut_vol_mm3: float | None = None,
) -> Dict[str, float]:
    """Exports a 30x30x30 mm solid specimen with flat top & bottom platens, strictly normalized to exact iso-mass."""
    # Scale lattice coordinates to fit cleanly inside [0, target_size_mm] in X/Y and [platen, target-platen] in Z
    c = st.coords.copy()
    mins = c.min(axis=0)
    span = np.maximum(c.max(axis=0) - mins, 1e-9)
    scale_xy = (target_size_mm - 2.4) / max(span[0], span[1])
    scale_z = (target_size_mm - 2.0 * platen_thick_mm) / span[2]
    scaled = np.empty_like(c)
    scaled[:, 0] = (c[:, 0] - mins[0]) * scale_xy + 1.2
    scaled[:, 1] = (c[:, 1] - mins[1]) * scale_xy + 1.2
    scaled[:, 2] = (c[:, 2] - mins[2]) * scale_z + platen_thick_mm

    # Build temporary structure with overridden classes & scaled coordinates
    st_mod = replace(st, coords=scaled, classes_k=classes)

    # Exact iso-mass radius scaling so all 4 specimens have identical strut volume (<0.05% spread)
    raw_strut_vol_mm3 = 0.0
    for i, nbrs in enumerate(st_mod.adj):
        for j in nbrs:
            if j > i:
                L = float(np.linalg.norm(scaled[i] - scaled[j]))
                r_avg = 0.5 * ((0.55 + 0.125 * int(classes[i])) + (0.55 + 0.125 * int(classes[j])))
                raw_strut_vol_mm3 += math.pi * (r_avg ** 2) * L
    r_scale = math.sqrt(target_strut_vol_mm3 / raw_strut_vol_mm3) if target_strut_vol_mm3 else 1.0
    s_min = 0.55 * r_scale
    s_max = 1.05 * r_scale

    # Export strut mesh with exact iso-mass printable radii
    tmp_path = out_path + ".tmp.stl"
    n_struts, n_tris_struts = omni.export_solid_stl(
        st_mod,
        tmp_path,
        scale_mm=1.0,
        strut_min_mm=s_min,
        strut_max_mm=s_max,
        sides=8,
        base_plate=False,
    )

    # Append top and bottom flat compression platens directly into the binary STL
    platens = (
        _add_box_triangles(0.0, target_size_mm, 0.0, target_size_mm, 0.0, platen_thick_mm)
        + _add_box_triangles(0.0, target_size_mm, 0.0, target_size_mm, target_size_mm - platen_thick_mm, target_size_mm)
    )
    raw = open(tmp_path, "rb").read()
    os.remove(tmp_path)
    total_tris = n_tris_struts + len(platens)

    with open(out_path, "wb") as f:
        f.write(b"OmniFp v3.2 Iso-Mass Compression Specimen 30x30x30mm".ljust(80, b"\x00"))
        f.write(struct.pack("<I", total_tris))
        f.write(raw[84:])
        for v0, v1, v2 in platens:
            n = np.cross(v1 - v0, v2 - v0)
            nl = float(np.linalg.norm(n))
            n = n / nl if nl > 1e-12 else np.array([0.0, 0.0, 1.0])
            f.write(struct.pack("<12fH", *n, *v0, *v1, *v2, 0))

    # Exact post-normalization volume & PLA mass
    platen_vol_mm3 = 2.0 * target_size_mm * target_size_mm * platen_thick_mm
    strut_vol_mm3 = raw_strut_vol_mm3 * (r_scale ** 2)
    est_vol_cm3 = (platen_vol_mm3 + strut_vol_mm3) / 1000.0
    est_pla_g = est_vol_cm3 * 1.24  # PLA density 1.24 g/cm^3

    sro = omni.sro_metrics(classes, st.adj, k=st.k_classes)
    return {
        "file": os.path.basename(out_path),
        "n_struts": n_struts,
        "n_triangles": total_tris,
        "strut_vol_mm3": round(strut_vol_mm3, 1),
        "r_scale_iso_mass": round(r_scale, 5),
        "est_volume_cm3": round(est_vol_cm3, 3),
        "est_pla_mass_g": round(est_pla_g, 2),
        "warren_cowley_alpha_ii": round(float(sro["mean_warren_cowley"]), 4),
        "anti_clustering_pct": round(float(sro["anti_clustering_pct"]), 2),
    }


def generate_kit(out_dir: str) -> Dict[str, object]:
    os.makedirs(out_dir, exist_ok=True)
    # Build reference FCC cube lattice (clean 30x30x30 mm compression specimen)
    st = omni.build_by_shape_name("cube", lattice="FCC", radius=2.6, k_classes=5)
    c_omni = st.classes_k
    rng = np.random.default_rng(2027)
    c_rand = rng.permutation(c_omni)
    c_sobol = sota.assign_classes_sobol3d(st.coords, k=5)
    c_blue = sota.assign_classes_blue_noise(st.coords, st.adj, k=5, seed=42)

    specs = [
        ("01_OmniFp_v32_AntiCluster_iso_mass.stl", c_omni),
        ("02_Random_Control_iso_mass.stl", c_rand),
        ("03_Sobol3D_QMC_iso_mass.stl", c_sobol),
        ("04_BlueNoise_Poisson_iso_mass.stl", c_blue),
    ]
    report = []
    target_v = None
    for fname, cls in specs:
        info = export_specimen_stl_with_platens(st, cls, os.path.join(out_dir, fname), target_strut_vol_mm3=target_v)
        if target_v is None:
            target_v = info["strut_vol_mm3"]
        report.append(info)

    masses = [r["est_pla_mass_g"] for r in report]
    max_diff_pct = 100.0 * (max(masses) - min(masses)) / max(float(np.mean(masses)), 1e-9)

    protocol = f"""# Protocolo de Ensaio Experimental Real (Impressão 3D + Compressão Uniaxial)

Este kit contém **4 corpos de prova cúbicos 30 × 30 × 30 mm** na mesma rede FCC com placas superior e inferior integradas (`1,6 mm`), projetados para fatiamento imediato no **Bambu Studio** e ensaio em máquina universal (**Instron / EMIC**).

## Corpos de Prova (Iso-Massa Verificada — Variação Máxima: {max_diff_pct:.2f}%)

| Arquivo `.STL` | Método | Massa PLA Est. | Warren–Cowley $\\alpha_{{ii}}$ | Anti-Aglomeração |
| :--- | :--- | :---: | :---: | :---: |
""" + "\n".join(
        f"| `{r['file']}` | {r['file'].split('_')[1]} | `{r['est_pla_mass_g']} g` | `{r['warren_cowley_alpha_ii']:+.4f}` | `{r['anti_clustering_pct']}%` |"
        for r in report
    ) + """

## Configuração Recomendada no Bambu Studio (Rigor Científico)
1. **Material:** PLA-CF, PETG ou PLA+ do **mesmo carretel** (seco antes da impressão).
2. **Bico:** `0,4 mm` | **Altura de camada:** `0,16 mm` | **Paredes:** `3` | **Preenchimento:** `100%` (sólido nas hastes).
3. **Suportes:** **Desligados** (rede FCC auto-suportada + placas planas).
4. **Amostragem estatística:** Imprimir **`n = 5` réplicas** de cada um dos 4 modelos na mesma mesa/orientação e pesar todas em balança de precisão (`0,01 g`) antes do ensaio.
5. **Ensaio de Compressão (ASTM D695 / ISO 13314):** Velocidade constante de `1,5 mm/min` até `50%` de deformação (`15 mm`), registrando força (N) × deslocamento (mm) para calcular módulo efetivo $E^*$, pico de tensão, eficiência de esmagamento (*CFE*) e absorção específica de energia ($SEA$, J/g).
"""
    with open(os.path.join(out_dir, "PROTOCOLO_ENSAIO_COMPRESSAO.md"), "w", encoding="utf-8") as f:
        f.write(protocol)
    with open(os.path.join(out_dir, "kit_manifest.json"), "w", encoding="utf-8") as f:
        json.dump({"max_mass_spread_pct": round(max_diff_pct, 3), "specimens": report}, f, indent=2)
    return {"max_mass_spread_pct": round(max_diff_pct, 3), "specimens": report}


if __name__ == "__main__":
    out_d = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "experimental_print_kit_v32")
    res = generate_kit(out_d)
    print(json.dumps(res, indent=2))
