"""
calculix_timoshenko_audit.py — Real 3D Timoshenko Beam (B31: bending + torsion + shear)
and Linear Buckling (*BUCKLE) Validation using CalculiX 2.22 (ccx).

Compares OmniFp v3.0 graded 3D metamaterials (sphere_FCC, fib_cylinder, icosa_qc) against
equal-composition, strictly iso-mass random controls in PLA (E = 3500 MPa, nu = 0.36).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from typing import Dict, List, Optional, Tuple

import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import omni_f23_engine as omni
import fea_truss_benchmark as fea

DEFAULT_CCX_CANDIDATES = [
    r"C:\Users\notebook i5\sator_lab\tools\PrePoMax\PrePoMax v3.0.0\Solver\ccx_dynamic.exe",
    shutil.which("ccx") or "",
    shutil.which("ccx_dynamic") or "",
]


def find_ccx(explicit: Optional[str] = None) -> str:
    if explicit and os.path.isfile(explicit):
        return explicit
    for cand in DEFAULT_CCX_CANDIDATES:
        if cand and os.path.isfile(cand):
            return cand
    raise FileNotFoundError("CalculiX (ccx) binary not found. Pass --ccx <path>.")


def _orthonormal_n1(vec: np.ndarray) -> Tuple[float, float, float]:
    L = float(np.linalg.norm(vec))
    if L < 1e-12:
        return (0.0, 0.0, 1.0)
    d = vec / L
    ref = np.array([0.0, 0.0, 1.0]) if abs(d[2]) < 0.85 else np.array([1.0, 0.0, 0.0])
    n1 = np.cross(d, ref)
    n1 /= max(float(np.linalg.norm(n1)), 1e-12)
    return (float(n1[0]), float(n1[1]), float(n1[2]))


def write_b31_inp(
    inp_path: str,
    coords_mm: np.ndarray,
    edges: np.ndarray,
    radii_mm: np.ndarray,
    total_force_n: float = 200.0,
    youngs_mpa: float = 3500.0,
    nu: float = 0.36,
    platen_frac: float = 0.14,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Writes a CalculiX 2.22 3D Timoshenko Beam (B31) input deck with:
      - Step 1: *STATIC uniaxial Z compression (fixed bottom platen, downward Z load on top platen)
      - Step 2: *BUCKLE linear global buckling eigenvalue (critical load factor lambda_crit)
    """
    z = coords_mm[:, 2]
    z_min, z_max = float(z.min()), float(z.max())
    height = max(z_max - z_min, 1e-6)
    bot_nodes = np.where(z <= z_min + platen_frac * height)[0]
    top_nodes = np.where(z >= z_max - platen_frac * height)[0]
    top_nodes = np.setdiff1d(top_nodes, bot_nodes)

    f_per_node = -total_force_n / max(len(top_nodes), 1)

    # Group elements by quantized radius (5..9 discrete bins -> compact .inp)
    r_quant = np.round(radii_mm, 5)
    unique_r = sorted(set(float(r) for r in r_quant))

    with open(inp_path, "w", encoding="utf-8") as f:
        f.write("*HEADING\nOmniFp v3.0 CalculiX B31 Timoshenko + Buckling Audit\n")
        f.write("*NODE, NSET=NALL\n")
        for idx, (x, y, zz) in enumerate(coords_mm, start=1):
            f.write(f"{idx}, {x:.6f}, {y:.6f}, {zz:.6f}\n")

        # Elements grouped by radius bin
        elem_id = 1
        bin_elems: Dict[float, List[int]] = {r: [] for r in unique_r}
        for e_idx, (i, j) in enumerate(edges):
            r = float(r_quant[e_idx])
            bin_elems[r].append(elem_id)
            elem_id += 1

        f.write("*ELEMENT, TYPE=B31, ELSET=EALL\n")
        for e_idx, (i, j) in enumerate(edges, start=1):
            f.write(f"{e_idx}, {int(i) + 1}, {int(j) + 1}\n")

        for b_idx, r in enumerate(unique_r, start=1):
            f.write(f"*ELSET, ELSET=ERAD_{b_idx}\n")
            eids = bin_elems[r]
            for k in range(0, len(eids), 12):
                f.write(", ".join(str(e) for e in eids[k:k + 12]) + "\n")

        f.write("*NSET, NSET=NBOT\n")
        for k in range(0, len(bot_nodes), 12):
            f.write(", ".join(str(int(n) + 1) for n in bot_nodes[k:k + 12]) + "\n")

        f.write("*NSET, NSET=NTOP\n")
        for k in range(0, len(top_nodes), 12):
            f.write(", ".join(str(int(n) + 1) for n in top_nodes[k:k + 12]) + "\n")

        f.write("*MATERIAL, NAME=PLA\n")
        f.write("*ELASTIC\n")
        f.write(f"{youngs_mpa:.2f}, {nu:.4f}\n")
        f.write("*DENSITY\n1.24e-9\n")

        for b_idx, r in enumerate(unique_r, start=1):
            # Equivalent-area square cross-section (s = r * sqrt(pi) -> A = s^2 = pi * r^2)
            # Irrational normal vector avoids collinearity with any 3D beam axis in gen3dnor
            s_eq = r * math.sqrt(math.pi)
            f.write(f"*BEAM SECTION, ELSET=ERAD_{b_idx}, MATERIAL=PLA, SECTION=RECT\n")
            f.write(f"{s_eq:.6f}, {s_eq:.6f}\n")
            f.write("0.316228, 0.547723, 0.774597\n")

        f.write("*BOUNDARY\n")
        f.write("NBOT, 1, 6, 0.0\n")
        f.write("NTOP, 1, 2, 0.0\n")
        f.write("NTOP, 4, 6, 0.0\n")

        # Step 1: Static Timoshenko B31
        f.write("*STEP\n*STATIC\n*CLOAD\n")
        for n in top_nodes:
            f.write(f"{int(n) + 1}, 3, {f_per_node:.6f}\n")
        f.write("*NODE PRINT, NSET=NTOP\nU\n")
        f.write("*EL PRINT, ELSET=EALL\nS\n")
        f.write("*END STEP\n")

        # Step 2: Linear Buckling (*BUCKLE)
        f.write("*STEP\n*BUCKLE\n3\n*CLOAD\n")
        for n in top_nodes:
            f.write(f"{int(n) + 1}, 3, {f_per_node:.6f}\n")
        f.write("*END STEP\n")

    return bot_nodes, top_nodes


def parse_ccx_dat(dat_path: str) -> Dict[str, float]:
    """Extracts mean top Z deflection, max von Mises stress (MPa), and lowest positive buckling factor."""
    text = open(dat_path, "r", encoding="utf-8", errors="replace").read()

    # 1. Displacements on NTOP (vz = column 4)
    uz_vals: List[float] = []
    in_disp = False
    for line in text.splitlines():
        if "displacements (vx,vy,vz)" in line.lower():
            in_disp = True
            continue
        if in_disp:
            s = line.strip()
            if not s:
                if uz_vals:
                    in_disp = False
                continue
            parts = s.split()
            if len(parts) >= 4 and parts[0].isdigit():
                try:
                    uz_vals.append(abs(float(parts[3])))
                except ValueError:
                    pass

    # 2. Stresses (sxx, syy, szz, sxy, sxz, syz) -> exact von Mises
    vm_max = 0.0
    in_stress = False
    for line in text.splitlines():
        if "stresses (elem, integ.pnt.,sxx" in line.lower():
            in_stress = True
            continue
        if in_stress:
            s = line.strip()
            if not s:
                if vm_max > 0:
                    in_stress = False
                continue
            parts = s.split()
            if len(parts) >= 8 and parts[0].isdigit():
                try:
                    sxx, syy, szz, sxy, sxz, syz = [float(x) for x in parts[2:8]]
                    vm = math.sqrt(
                        0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2 + (szz - sxx) ** 2)
                        + 3.0 * (sxy ** 2 + sxz ** 2 + syz ** 2)
                    )
                    if vm > vm_max:
                        vm_max = vm
                except ValueError:
                    pass

    # 3. Buckling factor (lowest positive)
    buck_factors: List[float] = []
    in_buck = False
    for line in text.splitlines():
        if "b u c k l i n g   f a c t o r" in line.lower():
            in_buck = True
            continue
        if in_buck:
            m = re.match(r"^\s*\d+\s+([+-]?\d+\.\d+(?:[eE][+-]?\d+)?)", line)
            if m:
                val = float(m.group(1))
                if val > 0:
                    buck_factors.append(val)

    mean_uz = float(np.mean(uz_vals)) if uz_vals else 0.0
    min_buck = min(buck_factors) if buck_factors else 0.0
    return {
        "mean_top_deflection_mm": mean_uz,
        "max_von_mises_mpa": vm_max,
        "buckling_factor": min_buck,
    }


def run_single_ccx(
    ccx_exe: str,
    coords_mm: np.ndarray,
    edges: np.ndarray,
    radii_mm: np.ndarray,
    work_dir: str,
    job_name: str,
    total_force_n: float = 200.0,
) -> Dict[str, float]:
    inp_path = os.path.join(work_dir, f"{job_name}.inp")
    write_b31_inp(inp_path, coords_mm, edges, radii_mm, total_force_n=total_force_n)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "4"
    proc = subprocess.run(
        [ccx_exe, "-i", job_name],
        cwd=work_dir,
        env=env,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=120,
    )
    dat_path = os.path.join(work_dir, f"{job_name}.dat")
    if proc.returncode != 0 or not os.path.isfile(dat_path):
        raise RuntimeError(f"CalculiX failed ({proc.returncode}): {proc.stderr[:400]} {proc.stdout[-400:]}")
    res = parse_ccx_dat(dat_path)
    res["stiffness_n_per_mm"] = total_force_n / max(res["mean_top_deflection_mm"], 1e-12)
    return res


def radii_iso_mass(
    coords_mm: np.ndarray,
    edges: np.ndarray,
    classes: np.ndarray,
    k_classes: int,
    r_min_mm: float = 0.70,
    r_max_mm: float = 1.40,
    target_vol: Optional[float] = None,
) -> Tuple[np.ndarray, float]:
    lengths = np.linalg.norm(coords_mm[edges[:, 1]] - coords_mm[edges[:, 0]], axis=1)
    denom = max(1, k_classes - 1)
    t = 0.5 * (classes[edges[:, 0]] + classes[edges[:, 1]]) / denom
    radii = r_min_mm + (r_max_mm - r_min_mm) * t
    vol = float(np.sum(math.pi * (radii ** 2) * lengths))
    if target_vol is not None and vol > 0:
        scale = math.sqrt(target_vol / vol)
        radii = radii * scale
        vol = float(np.sum(math.pi * (radii ** 2) * lengths))
    return radii, vol


def audit_shape_calculix(
    st: omni.UniversalStructure,
    ccx_exe: str,
    scale_mm: float = 8.0,
    random_trials: int = 12,
    total_force_n: float = 200.0,
) -> Dict[str, object]:
    coords_mm = st.coords * scale_mm
    edges = fea.extract_edges(st.adj)
    omni_r, ref_vol = radii_iso_mass(coords_mm, edges, st.classes_k, st.k_classes)

    with tempfile.TemporaryDirectory(prefix="ccx_omni_") as tmp:
        omni_res = run_single_ccx(ccx_exe, coords_mm, edges, omni_r, tmp, "omni", total_force_n)
        rng = np.random.default_rng(2027)
        rand_runs = []
        for idx in range(random_trials):
            perm = rng.permutation(st.classes_k)
            r_p, _ = radii_iso_mass(coords_mm, edges, perm, st.k_classes, target_vol=ref_vol)
            rand_runs.append(run_single_ccx(ccx_exe, coords_mm, edges, r_p, tmp, f"rand_{idx}", total_force_n))

    r_stiff = np.array([r["stiffness_n_per_mm"] for r in rand_runs])
    r_vm = np.array([r["max_von_mises_mpa"] for r in rand_runs])
    r_buck = np.array([r["buckling_factor"] for r in rand_runs])

    stiff_gain = 100.0 * (omni_res["stiffness_n_per_mm"] - float(r_stiff.mean())) / max(float(r_stiff.mean()), 1e-12)
    vm_red = 100.0 * (float(r_vm.mean()) - omni_res["max_von_mises_mpa"]) / max(float(r_vm.mean()), 1e-12)
    buck_gain = 100.0 * (omni_res["buckling_factor"] - float(r_buck.mean())) / max(float(r_buck.mean()), 1e-12)

    p_stiff = float((1 + np.sum(r_stiff >= omni_res["stiffness_n_per_mm"])) / (len(r_stiff) + 1))
    p_vm = float((1 + np.sum(r_vm <= omni_res["max_von_mises_mpa"])) / (len(r_vm) + 1))
    p_buck = float((1 + np.sum(r_buck >= omni_res["buckling_factor"])) / (len(r_buck) + 1))

    return {
        "name": st.name,
        "nodes": int(len(st.coords)),
        "beams_b31": int(len(edges)),
        "volume_mm3": round(ref_vol, 2),
        "trials": int(random_trials),
        "omni_stiffness_n_mm": round(omni_res["stiffness_n_per_mm"], 2),
        "rand_stiffness_mean": round(float(r_stiff.mean()), 2),
        "stiffness_gain_pct": round(stiff_gain, 2),
        "p_stiffness": round(p_stiff, 4),
        "omni_vm_mpa": round(omni_res["max_von_mises_mpa"], 3),
        "rand_vm_mean": round(float(r_vm.mean()), 3),
        "vm_reduction_pct": round(vm_red, 2),
        "p_vm": round(p_vm, 4),
        "omni_buckling_factor": round(omni_res["buckling_factor"], 2),
        "rand_buckling_mean": round(float(r_buck.mean()), 2),
        "buckling_gain_pct": round(buck_gain, 2),
        "p_buckling": round(p_buck, 4),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="CalculiX 2.22 3D Timoshenko B31 + Buckling Audit for OmniFp v3.0")
    parser.add_argument("--ccx", default=None, help="Path to ccx / ccx_dynamic.exe")
    parser.add_argument("--trials", type=int, default=15, help="Random iso-mass controls per geometry")
    parser.add_argument("--out-json", default=None, help="Optional JSON output path")
    args = parser.parse_args()

    ccx_exe = find_ccx(args.ccx)
    suite = [
        omni.build_by_shape_name("sphere", lattice="FCC", radius=2.6, k_classes=5),
        omni.build_by_shape_name("fib_cylinder", radius=3.0, k_classes=5),
        omni.build_by_shape_name("icosa_qc", radius=2.6, k_classes=5),
    ]
    results = [audit_shape_calculix(st, ccx_exe, random_trials=args.trials) for st in suite]

    print(
        f"{'Geometria (B31)':<16} | {'Nós':>4} | {'Vigas':>5} | {'K Omni/Rand':>15} | {'ΔK%':>7} | "
        f"{'σ_vM Omni/Rand':>15} | {'Δσ%':>7} | {'λ_buck Omni/Rand':>17} | {'Δλ%':>7}"
    )
    print("-" * 116)
    for r in results:
        print(
            f"{r['name']:<16} | {r['nodes']:>4d} | {r['beams_b31']:>5d} | "
            f"{r['omni_stiffness_n_mm']:>7.1f}/{r['rand_stiffness_mean']:<7.1f} | {r['stiffness_gain_pct']:>+6.2f}% | "
            f"{r['omni_vm_mpa']:>7.2f}/{r['rand_vm_mean']:<7.2f} | {r['vm_reduction_pct']:>+6.2f}% | "
            f"{r['omni_buckling_factor']:>8.1f}/{r['rand_buckling_mean']:<8.1f} | {r['buckling_gain_pct']:>+6.2f}%"
        )

    if args.out_json:
        with open(args.out_json, "w", encoding="utf-8") as f:
            json.dump(results, f, indent=2)
        print(f"Saved JSON report to {args.out_json}")


if __name__ == "__main__":
    main()
