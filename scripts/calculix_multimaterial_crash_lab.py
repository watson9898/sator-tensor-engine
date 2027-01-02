"""
calculix_multimaterial_crash_lab.py — Real Non-Linear Elastoplastic Compression Crash-Lab
using CalculiX 2.22 (ccx_dynamic.exe) across 5 Industrial Materials (Polymers to Aerospace Superalloys):
  1. PLA (FDM Polymer):             E = 3,500 MPa,   nu = 0.36, sigma_y = 55 MPa,    rho = 1.24 g/cm^3
  2. PA12-CF (SLS Nylon Carbon):    E = 6,200 MPa,   nu = 0.38, sigma_y = 85 MPa,    rho = 1.18 g/cm^3
  3. AlSi10Mg (SLM Aluminum):       E = 70,000 MPa,  nu = 0.33, sigma_y = 240 MPa,   rho = 2.67 g/cm^3
  4. Ti-6Al-4V Gr5 (SLM Titanium):  E = 114,000 MPa, nu = 0.34, sigma_y = 880 MPa,   rho = 4.43 g/cm^3
  5. Inconel 718 (LPBF Superalloy): E = 205,000 MPa, nu = 0.29, sigma_y = 1,035 MPa, rho = 8.19 g/cm^3

Simulates real non-linear *STEP, NLGEOM + *PLASTIC (bilinear isotropic hardening) compression of
strictly iso-mass 3D Timoshenko B31 lattice cubes comparing:
  - OmniFp v3.3 (Anti-Clustered)
  - Random Control
  - Sobol 3D (QMC)
  - Blue Noise (Greedy)

Extracts:
  - Real Force (kN) vs. Displacement (mm) curves
  - Specific Energy Absorption SEA (J/g)
  - Peak von Mises Stress sigma_vM (MPa) & Yield Safety Margin
  - Generates 300-DPI figure (v33_multimaterial_calculix_crash.png) + 3D stress collapse MP4 (v33_calculix_plastic_collapse.mp4).
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import tempfile
from typing import Dict, List, Tuple

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Line3DCollection

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS = os.path.join(ROOT, "scripts")
IMG_DIR = os.path.join(ROOT, "docs", "images")
VID_DIR = os.path.join(ROOT, "docs", "videos")
os.makedirs(IMG_DIR, exist_ok=True)
os.makedirs(VID_DIR, exist_ok=True)
if SCRIPTS not in sys.path:
    sys.path.insert(0, SCRIPTS)

import omni_f23_engine as omni
import fea_truss_benchmark as fea
import sota_competitive_benchmark as sota

CCX_EXE = r"C:\Users\notebook i5\sator_lab\tools\PrePoMax\PrePoMax v3.0.0\Solver\ccx_dynamic.exe"

MATERIALS = [
    {"id": "PLA",       "label": "PLA (FDM)",        "E": 3500.0,   "nu": 0.36, "sy": 55.0,   "su": 65.0,   "eu": 0.06, "rho": 1.24e-3, "disp_mm": 1.8},
    {"id": "PA12_CF",   "label": "PA12-CF (SLS)",    "E": 6200.0,   "nu": 0.38, "sy": 85.0,   "su": 102.0,  "eu": 0.07, "rho": 1.18e-3, "disp_mm": 1.8},
    {"id": "AlSi10Mg",  "label": "AlSi10Mg (SLM)",   "E": 70000.0,  "nu": 0.33, "sy": 240.0,  "su": 330.0,  "eu": 0.08, "rho": 2.67e-3, "disp_mm": 0.9},
    {"id": "Ti6Al4V",   "label": "Ti-6Al-4V (SLM)",  "E": 114000.0, "nu": 0.34, "sy": 880.0,  "su": 1050.0, "eu": 0.10, "rho": 4.43e-3, "disp_mm": 1.2},
    {"id": "Inconel718","label": "Inconel 718 (LPBF)","E": 205000.0,"nu": 0.29, "sy": 1035.0, "su": 1240.0, "eu": 0.12, "rho": 8.19e-3, "disp_mm": 0.9},
]


def run_ccx_elastoplastic(
    coords_mm: np.ndarray,
    edges: np.ndarray,
    radii_mm: np.ndarray,
    mat: Dict[str, float],
    n_increments: int = 10,
) -> Dict[str, object]:
    """
    Runs a real non-linear elastoplastic (*NLGEOM + *PLASTIC) B31 Timoshenko beam compression
    in CalculiX 2.22 and parses Force(t), Disp(t), element von Mises stress, and nodal displacements.
    """
    z_min, z_max = float(coords_mm[:, 2].min()), float(coords_mm[:, 2].max())
    z_span = z_max - z_min
    tol = 0.08 * z_span
    bot_nodes = np.where(coords_mm[:, 2] <= z_min + tol)[0]
    top_nodes = np.where(coords_mm[:, 2] >= z_max - tol)[0]

    # Exact mass (grams) = sum(pi * r^2 * L) * rho (g/mm^3)
    lens = np.linalg.norm(coords_mm[edges[:, 1]] - coords_mm[edges[:, 0]], axis=1)
    vol_mm3 = float(np.sum(math.pi * (radii_mm ** 2) * lens))
    mass_g = vol_mm3 * mat["rho"]

    # Bin edges into 5 equivalent-area rectangular B31 sections (side s = r * sqrt(pi))
    r_unique = np.linspace(float(radii_mm.min()), float(radii_mm.max()), 5)
    edge_bins = np.argmin(np.abs(radii_mm[:, None] - r_unique[None, :]), axis=1)

    with tempfile.TemporaryDirectory(prefix="ccx_nl_") as tmp:
        inp_path = os.path.join(tmp, "job.inp")
        lines = ["*HEADING", f"OmniFp v3.3 Multi-Material NLGEOM Plastic CrashLab - {mat['id']}"]
        lines.append("*NODE, NSET=NALL")
        for idx, (x, y, z) in enumerate(coords_mm, start=1):
            lines.append(f"{idx}, {x:.5f}, {y:.5f}, {z:.5f}")

        for b in range(5):
            eids = np.where(edge_bins == b)[0]
            if len(eids) == 0:
                continue
            lines.append(f"*ELEMENT, TYPE=B31, ELSET=EGRP{b}")
            for ei in eids:
                n1, n2 = int(edges[ei, 0]) + 1, int(edges[ei, 1]) + 1
                lines.append(f"{ei + 1}, {n1}, {n2}")

        lines.append("*NSET, NSET=BOT")
        for k0 in range(0, len(bot_nodes), 10):
            lines.append(", ".join(str(int(i) + 1) for i in bot_nodes[k0 : k0 + 10]))
        lines.append("*NSET, NSET=TOP")
        for k0 in range(0, len(top_nodes), 10):
            lines.append(", ".join(str(int(i) + 1) for i in top_nodes[k0 : k0 + 10]))

        lines.append(f"*MATERIAL, NAME={mat['id']}")
        lines.append("*ELASTIC")
        lines.append(f"{mat['E']:.1f}, {mat['nu']:.3f}")
        lines.append("*PLASTIC")
        lines.append(f"{mat['sy']:.2f}, 0.0")
        lines.append(f"{mat['su']:.2f}, {mat['eu']:.4f}")

        for b in range(5):
            if not np.any(edge_bins == b):
                continue
            s = float(r_unique[b]) * math.sqrt(math.pi)
            lines.append(f"*BEAM SECTION, ELSET=EGRP{b}, MATERIAL={mat['id']}, SECTION=RECT")
            lines.append(f"{s:.5f}, {s:.5f}")
            lines.append("0.316228, 0.547723, 0.774597")

        dt = 1.0 / n_increments
        lines.append("*STEP, NLGEOM, INC=40")
        lines.append("*STATIC")
        lines.append(f"{dt:.4f}, 1.0, 0.005, {dt:.4f}")
        lines.append("*BOUNDARY")
        lines.append("BOT, 1, 6, 0.0")
        lines.append(f"TOP, 3, 3, {-mat['disp_mm']:.4f}")
        lines.append("TOP, 1, 2, 0.0")
        lines.append("*NODE PRINT, NSET=TOP, TOTALS=ONLY")
        lines.append("RF")
        lines.append("*EL PRINT, ELSET=EALL")
        # Define EALL via individual groups in output
        lines.pop()  # remove EALL line
        for b in range(5):
            if np.any(edge_bins == b):
                lines.append(f"*EL PRINT, ELSET=EGRP{b}")
                lines.append("S")
        lines.append("*END STEP")

        with open(inp_path, "w", encoding="ascii") as f:
            f.write("\n".join(lines) + "\n")

        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = "4"
        proc = subprocess.run([CCX_EXE, "-i", "job"], cwd=tmp, env=env, capture_output=True, text=True, timeout=60)
        dat_path = os.path.join(tmp, "job.dat")
        if not os.path.exists(dat_path):
            raise RuntimeError(f"CalculiX failed for {mat['id']}: {proc.stdout[-300:]} {proc.stderr[-300:]}")

        # Parse reaction force history & final von Mises stress per element from job.dat
        times: List[float] = [0.0]
        forces_n: List[float] = [0.0]
        el_vm: Dict[int, float] = {}
        cur_time = 0.0
        in_rf = False
        in_s = False

        with open(dat_path, "r", encoding="latin-1") as f:
            for ln in f:
                low = ln.lower()
                if "total force" in low and "top" in low:
                    in_rf = True
                    in_s = False
                    parts = low.split("time")
                    if len(parts) > 1:
                        try:
                            cur_time = float(parts[-1].strip())
                        except Exception:
                            pass
                    continue
                if "stresses (elem, integ.pnt.,sxx" in low:
                    in_s = True
                    in_rf = False
                    continue
                st_ln = ln.strip()
                if not st_ln:
                    continue
                if in_rf:
                    toks = st_ln.split()
                    if len(toks) >= 3:
                        try:
                            fz = abs(float(toks[2]))
                            times.append(cur_time)
                            forces_n.append(fz)
                            in_rf = False
                        except ValueError:
                            pass
                elif in_s:
                    toks = st_ln.split()
                    if len(toks) >= 8:
                        try:
                            eid = int(toks[0])
                            sxx, syy, szz, sxy, sxz, syz = map(float, toks[2:8])
                            vm = math.sqrt(
                                0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2 + (szz - sxx) ** 2)
                                + 3.0 * (sxy ** 2 + sxz ** 2 + syz ** 2)
                            )
                            el_vm[eid] = max(el_vm.get(eid, 0.0), vm)
                        except ValueError:
                            in_s = False

    t_arr = np.array(times, dtype=float)
    disp_arr = t_arr * mat["disp_mm"]
    f_arr = np.array(forces_n, dtype=float)
    # Energy absorbed (Joules) = integral(F [N] * dx [m]) = trapz(F, disp_mm) / 1000
    energy_j = float(np.trapezoid(f_arr, disp_arr) / 1000.0) if hasattr(np, "trapezoid") else float(np.trapz(f_arr, disp_arr) / 1000.0)
    sea_j_per_g = energy_j / max(mass_g, 1e-9)
    peak_force_kn = float(np.max(f_arr) / 1000.0)
    mean_force_kn = float(np.mean(f_arr[1:]) / 1000.0) if len(f_arr) > 1 else 0.0
    cfe = mean_force_kn / max(peak_force_kn, 1e-9)
    vm_vals = np.array([el_vm.get(ei + 1, 0.0) for ei in range(len(edges))], dtype=float)
    peak_vm = float(np.max(vm_vals)) if len(vm_vals) else 0.0
    pct_yielded = float(100.0 * np.mean(vm_vals >= mat["sy"] * 0.98)) if len(vm_vals) else 0.0

    return {
        "material": mat["id"],
        "mass_g": round(mass_g, 2),
        "max_disp_mm": round(float(disp_arr[-1]), 3),
        "peak_force_kn": round(peak_force_kn, 3),
        "energy_j": round(energy_j, 3),
        "sea_j_per_g": round(sea_j_per_g, 4),
        "cfe": round(cfe, 4),
        "peak_vm_mpa": round(peak_vm, 2),
        "pct_struts_yielded": round(pct_yielded, 2),
        "disp_curve_mm": [round(float(x), 4) for x in disp_arr],
        "force_curve_kn": [round(float(x / 1000.0), 4) for x in f_arr],
        "el_vm": vm_vals,
    }


def build_iso_mass_radii(coords_mm: np.ndarray, edges: np.ndarray, classes: np.ndarray, target_vol_mm3: float | None = None) -> Tuple[np.ndarray, float]:
    lens = np.linalg.norm(coords_mm[edges[:, 1]] - coords_mm[edges[:, 0]], axis=1)
    r_node = 0.55 + 0.125 * classes.astype(float)
    r_edge = 0.5 * (r_node[edges[:, 0]] + r_node[edges[:, 1]])
    vol = float(np.sum(math.pi * (r_edge ** 2) * lens))
    if target_vol_mm3 is not None:
        r_edge = r_edge * math.sqrt(target_vol_mm3 / vol)
        vol = target_vol_mm3
    return r_edge, vol


def main():
    # Use a compact 30x30x30 mm FCC cube (radius=2.0 -> ~150 nodes, ~750 beams) for fast exact NLGEOM convergence
    st = omni.build_by_shape_name("cube", lattice="FCC", radius=2.0, k_classes=5)
    c = st.coords.copy()
    mins = c.min(axis=0)
    span = np.maximum(c.max(axis=0) - mins, 1e-9)
    coords_mm = (c - mins) / span * 30.0
    edges = fea.extract_edges(st.adj)

    c_omni = st.classes_k
    rng = np.random.default_rng(2027)
    c_rand = rng.permutation(c_omni)
    c_sobol = sota.assign_classes_sobol3d(st.coords, k=5)
    c_blue = sota.assign_classes_blue_noise(st.coords, st.adj, k=5, seed=42)

    r_omni, target_v = build_iso_mass_radii(coords_mm, edges, c_omni, None)
    r_rand, _ = build_iso_mass_radii(coords_mm, edges, c_rand, target_v)
    r_sobol, _ = build_iso_mass_radii(coords_mm, edges, c_sobol, target_v)
    r_blue, _ = build_iso_mass_radii(coords_mm, edges, c_blue, target_v)

    methods = [
        ("OmniFp_v3.3", r_omni),
        ("Random", r_rand),
        ("Sobol3D", r_sobol),
        ("BlueNoise", r_blue),
    ]

    all_res: Dict[str, Dict[str, object]] = {}
    ti_vm_omni = None
    ti_vm_rand = None

    for mat in MATERIALS:
        all_res[mat["id"]] = {}
        for mname, rads in methods:
            res = run_ccx_elastoplastic(coords_mm, edges, rads, mat, n_increments=8)
            if mat["id"] == "Ti6Al4V" and mname == "OmniFp_v3.3":
                ti_vm_omni = res["el_vm"]
            if mat["id"] == "Ti6Al4V" and mname == "Random":
                ti_vm_rand = res["el_vm"]
            res_clean = {k: v for k, v in res.items() if k != "el_vm"}
            all_res[mat["id"]][mname] = res_clean
            print(
                f"[{mat['id']:10s} | {mname:11s}] Fmax={res_clean['peak_force_kn']:6.2f} kN | "
                f"SEA={res_clean['sea_j_per_g']:6.3f} J/g | vm_max={res_clean['peak_vm_mpa']:6.1f} MPa | "
                f"yielded={res_clean['pct_struts_yielded']:5.1f}%"
            )

    # 300-DPI Multi-Material Industrial Crash-Lab Figure
    plt.rcParams.update({
        "figure.facecolor": "#0b101b",
        "axes.facecolor": "#111827",
        "axes.edgecolor": "#334155",
        "axes.labelcolor": "#e2e8f0",
        "text.color": "#f1f5f9",
        "xtick.color": "#cbd5e1",
        "ytick.color": "#cbd5e1",
        "font.family": "DejaVu Sans",
    })
    fig, axes = plt.subplots(1, 3, figsize=(17, 5.4), dpi=300)
    fig.suptitle(
        "Laboratório Virtual CalculiX 2.22 (NLGEOM + PLASTIC B31) — 5 Materiais Industriais (Do PLA ao Inconel 718, Massa Idêntica)",
        fontsize=12.2, fontweight="bold", color="#38bdf8", y=0.98,
    )

    # Panel A: Force-Displacement Curve for Ti-6Al-4V (Titanium)
    m_colors = {"OmniFp_v3.3": "#34d399", "Random": "#f43f5e", "Sobol3D": "#fbbf24", "BlueNoise": "#38bdf8"}
    m_ls = {"OmniFp_v3.3": "-", "Random": "--", "Sobol3D": "-.", "BlueNoise": ":"}
    for mname, _ in methods:
        d = all_res["Ti6Al4V"][mname]
        axes[0].plot(d["disp_curve_mm"], d["force_curve_kn"], linestyle=m_ls[mname], color=m_colors[mname], lw=2.3, label=f"{mname} (SEA={d['sea_j_per_g']:.2f} J/g)")
    axes[0].set_xlabel("Deslocamento de Compressão (mm)")
    axes[0].set_ylabel("Força de Reação (kN)")
    axes[0].set_title("A. Curva Força × Deslocamento — Titânio Ti-6Al-4V", fontsize=9.8, fontweight="bold")
    axes[0].legend(fontsize=7.8, facecolor="#0f172a", edgecolor="#334155")
    axes[0].grid(True, linestyle="--", alpha=0.25)

    # Panel B: Specific Energy Absorption (SEA J/g) across all 5 materials (log-y or grouped bar)
    mat_ids = [m["id"] for m in MATERIALS]
    mat_labels = [m["label"] for m in MATERIALS]
    x = np.arange(len(mat_ids))
    w = 0.20
    for mi, (mname, _) in enumerate(methods):
        vals = [all_res[mid][mname]["sea_j_per_g"] for mid in mat_ids]
        axes[1].bar(x + (mi - 1.5) * w, vals, w, color=m_colors[mname], label=mname)
    axes[1].set_yscale("log")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(mat_labels, fontsize=8.0, rotation=15)
    axes[1].set_ylabel("Energia Específica Absorvida SEA (J/g, escala log)")
    axes[1].set_title("B. SEA (J/g) do PLA ao Inconel 718 (Iso-Massa)", fontsize=9.8, fontweight="bold")
    axes[1].legend(fontsize=7.6, facecolor="#0f172a", edgecolor="#334155")
    axes[1].grid(axis="y", which="both", linestyle="--", alpha=0.25)

    # Panel C: % Struts Yielded (Plastic Damage) — OmniFp vs Random across all 5 materials
    y_omni = [all_res[mid]["OmniFp_v3.3"]["pct_struts_yielded"] for mid in mat_ids]
    y_rand = [all_res[mid]["Random"]["pct_struts_yielded"] for mid in mat_ids]
    y_sob = [all_res[mid]["Sobol3D"]["pct_struts_yielded"] for mid in mat_ids]
    w3 = 0.25
    axes[2].bar(x - w3, y_omni, w3, color="#34d399", label="OmniFp v3.3 (Nosso)")
    axes[2].bar(x, y_sob, w3, color="#fbbf24", label="Sobol 3D (QMC)")
    axes[2].bar(x + w3, y_rand, w3, color="#f43f5e", label="Controle Aleatório")
    axes[2].set_xticks(x)
    axes[2].set_xticklabels(mat_labels, fontsize=8.0, rotation=15)
    axes[2].set_ylabel("Hastes em Escoamento Plástico (%, menor = mais seguro)")
    axes[2].set_title("C. Dano Plástico Acumulado (CalculiX NLGEOM)", fontsize=9.8, fontweight="bold")
    axes[2].legend(fontsize=7.8, facecolor="#0f172a", edgecolor="#334155")
    axes[2].grid(axis="y", linestyle="--", alpha=0.25)

    plt.tight_layout(rect=[0, 0.02, 1, 0.92])
    fig_path = os.path.join(IMG_DIR, "v33_multimaterial_calculix_crash.png")
    plt.savefig(fig_path, dpi=300, facecolor=fig.get_facecolor())
    plt.close(fig)
    print("Saved Multi-Material Crash figure:", fig_path)

    # Generate 3D Rotating Stress-Map Comparison Video (MP4) for Titanium Ti-6Al-4V: OmniFp vs Random
    mp4_path = os.path.join(VID_DIR, "v33_calculix_plastic_collapse.mp4")
    segs = np.stack([coords_mm[edges[:, 0]], coords_mm[edges[:, 1]]], axis=1)
    vmax = max(float(np.max(ti_vm_omni)), float(np.max(ti_vm_rand)), 880.0)
    cmap = plt.get_cmap("plasma")
    cols_omni = cmap(np.clip(ti_vm_omni / vmax, 0.0, 1.0))
    cols_rand = cmap(np.clip(ti_vm_rand / vmax, 0.0, 1.0))

    with tempfile.TemporaryDirectory(prefix="ccx_vid_") as tmp:
        n_frames = 36
        for fr in range(n_frames):
            fig_v = plt.figure(figsize=(11.0, 5.2), dpi=140)
            fig_v.patch.set_facecolor("#0b101b")
            az = fr * (360.0 / n_frames)
            for idx_p, (title_p, cols_p, vm_p) in enumerate([
                (f"OmniFp v3.3 — Ti-6Al-4V\nσ_max={np.max(ti_vm_omni):.0f} MPa | Escoamento={all_res['Ti6Al4V']['OmniFp_v3.3']['pct_struts_yielded']:.1f}%", cols_omni, ti_vm_omni),
                (f"Controle Aleatório — Ti-6Al-4V\nσ_max={np.max(ti_vm_rand):.0f} MPa | Escoamento={all_res['Ti6Al4V']['Random']['pct_struts_yielded']:.1f}%", cols_rand, ti_vm_rand),
            ], start=1):
                ax_v = fig_v.add_subplot(1, 2, idx_p, projection="3d")
                ax_v.set_facecolor("#0f172a")
                lc = Line3DCollection(segs, colors=cols_p, linewidths=1.7, alpha=0.9)
                ax_v.add_collection3d(lc)
                ax_v.set_xlim(0, 30); ax_v.set_ylim(0, 30); ax_v.set_zlim(0, 30)
                ax_v.view_init(elev=22, azim=az)
                for a in (ax_v.xaxis, ax_v.yaxis, ax_v.zaxis):
                    a.pane.fill = False
                    a.pane.set_edgecolor("#1e293b")
                ax_v.set_title(title_p, fontsize=10, fontweight="bold", color="#34d399" if idx_p == 1 else "#fb7185")
            plt.tight_layout()
            plt.savefig(os.path.join(tmp, f"ccx_{fr:03d}.png"), dpi=140, facecolor=fig_v.get_facecolor())
            plt.close(fig_v)

        subprocess.run(
            [
                "ffmpeg", "-y", "-framerate", "15",
                "-i", os.path.join(tmp, "ccx_%03d.png"),
                "-vf", "scale=trunc(iw/2)*2:trunc(ih/2)*2",
                "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20",
                mp4_path,
            ],
            check=True,
            capture_output=True,
        )
    print("Saved CalculiX Plastic Collapse MP4:", mp4_path)

    if len(sys.argv) > 1:
        with open(sys.argv[1], "w", encoding="utf-8") as f:
            json.dump(all_res, f, indent=2)


if __name__ == "__main__":
    main()
