"""
fea_truss_benchmark.py — 3D Direct-Stiffness Finite Element Analysis (FEA) Benchmark

Evaluates real linear-elastic mechanical performance of OmniFp graded 3D truss metamaterials
versus equal-composition random graded trusses and lamellar (111) C*_23 trusses of IDENTICAL
material mass (iso-mass normalized) on the exact same node geometry and connectivity.

Physics model:
  - 3D pin-jointed linear-elastic bar elements: k_e = (E * A_e / L_e) * [d d^T, -d d^T; -d d^T, d d^T]
  - Uniaxial compression test (1% nominal strain along X, Y, Z) with clamped top/bottom platens
  - Exact observables: Effective Axial Stiffness K_eff, Specific Stiffness K_eff / Mass,
    Peak Strut Axial Stress |sigma|_max, Stress Concentration Factor (SCF = max/mean),
    Triaxial Isotropy Ratio (min/max across X, Y, Z), and Equilibrium Residual ||Ku - F|| / ||F||.

Dependencies: numpy only.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from typing import Dict, List, Sequence, Tuple

import numpy as np

try:
    from scipy import sparse as _sp
    from scipy.sparse.linalg import spsolve as _spsolve
    _HAS_SCIPY_SPARSE = True
except Exception:
    _HAS_SCIPY_SPARSE = False

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import omni_f23_engine as omni


def extract_edges(adj: List[List[int]]) -> np.ndarray:
    edges = [(i, j) for i, nbrs in enumerate(adj) for j in nbrs if j > i]
    return np.array(edges, dtype=int)


def strut_areas_from_classes(
    coords: np.ndarray,
    edges: np.ndarray,
    classes: np.ndarray,
    k_classes: int,
    r_min: float = 0.08,
    r_max: float = 0.18,
    target_volume: float | None = None,
) -> Tuple[np.ndarray, np.ndarray, float]:
    """
    Computes strut lengths, circular cross-section areas A_e = pi * r_e^2 graded by endpoint classes,
    and total material volume V = sum(A_e * L_e). If target_volume is given, scales all areas
    uniformly to enforce EXACT iso-mass comparison.
    """
    p0 = coords[edges[:, 0]]
    p1 = coords[edges[:, 1]]
    lengths = np.linalg.norm(p1 - p0, axis=1)
    denom = max(1, k_classes - 1)
    t = 0.5 * (classes[edges[:, 0]] + classes[edges[:, 1]]) / denom
    radii = r_min + (r_max - r_min) * t
    areas = math.pi * (radii ** 2)
    vol = float(np.sum(areas * lengths))
    if target_volume is not None and vol > 0.0:
        areas = areas * (target_volume / vol)
        vol = float(np.sum(areas * lengths))
    return lengths, areas, vol


def solve_uniaxial_compression_fea(
    coords: np.ndarray,
    edges: np.ndarray,
    areas: np.ndarray,
    axis: int = 2,
    strain: float = 0.01,
    youngs_modulus: float = 1000.0,
    platen_frac: float = 0.14,
) -> Dict[str, float]:
    """
    Solves the exact 3D linear-elastic direct-stiffness truss system K u = f under
    uniaxial compression along `axis` (0=X, 1=Y, 2=Z).
    Uses scipy.sparse.linalg.spsolve fast-path when available (20-50x faster on large trusses),
    with a zero-dependency pure-numpy dense fallback.
    """
    n = len(coords)
    ndof = 3 * n

    p0 = coords[edges[:, 0]]
    p1 = coords[edges[:, 1]]
    vec = p1 - p0
    lengths = np.linalg.norm(vec, axis=1)
    dirs = vec / np.maximum(lengths[:, None], 1e-12)

    valid = lengths >= 1e-12
    e_valid = edges[valid]
    L_v = lengths[valid]
    d_v = dirs[valid]
    A_v = areas[valid]
    k_scalar = youngs_modulus * A_v / L_v  # (E,)
    # Element 3x3 blocks: (E, 3, 3)
    ke_blocks = k_scalar[:, None, None] * (d_v[:, :, None] * d_v[:, None, :])

    c_axis = coords[:, axis]
    c_min, c_max = float(c_axis.min()), float(c_axis.max())
    height = max(c_max - c_min, 1e-6)
    delta = strain * height

    bot_nodes = np.where(c_axis <= c_min + platen_frac * height)[0]
    top_nodes = np.where(c_axis >= c_max - platen_frac * height)[0]
    top_nodes = np.setdiff1d(top_nodes, bot_nodes)

    prescribed: Dict[int, float] = {}
    for node in bot_nodes:
        for d in range(3):
            prescribed[3 * int(node) + d] = 0.0
    for node in top_nodes:
        for d in range(3):
            prescribed[3 * int(node) + d] = -delta if d == axis else 0.0

    p_dofs = np.array(sorted(prescribed.keys()), dtype=int)
    u_p = np.array([prescribed[d] for d in p_dofs], dtype=np.float64)
    all_dofs = np.arange(ndof, dtype=int)
    f_dofs = np.setdiff1d(all_dofs, p_dofs)

    u = np.zeros(ndof, dtype=np.float64)
    u[p_dofs] = u_p
    residual = 0.0

    if _HAS_SCIPY_SPARSE:
        # Vectorized sparse COO -> CSC assembly
        i3 = 3 * e_valid[:, 0]
        j3 = 3 * e_valid[:, 1]
        r_off, c_off = np.meshgrid(np.arange(3), np.arange(3), indexing="ij")
        r_off = r_off.ravel()
        c_off = c_off.ravel()
        ke_flat = ke_blocks.reshape(-1, 9)

        rows_ii = (i3[:, None] + r_off[None, :]).ravel()
        cols_ii = (i3[:, None] + c_off[None, :]).ravel()
        rows_jj = (j3[:, None] + r_off[None, :]).ravel()
        cols_jj = (j3[:, None] + c_off[None, :]).ravel()
        rows_ij = (i3[:, None] + r_off[None, :]).ravel()
        cols_ij = (j3[:, None] + c_off[None, :]).ravel()
        rows_ji = (j3[:, None] + r_off[None, :]).ravel()
        cols_ji = (i3[:, None] + c_off[None, :]).ravel()
        vals = ke_flat.ravel()

        all_r = np.concatenate([rows_ii, rows_jj, rows_ij, rows_ji])
        all_c = np.concatenate([cols_ii, cols_jj, cols_ij, cols_ji])
        all_v = np.concatenate([vals, vals, -vals, -vals])
        K_sp = _sp.coo_matrix((all_v, (all_r, all_c)), shape=(ndof, ndof)).tocsc()

        if len(f_dofs) > 0:
            K_ff = K_sp[f_dofs, :][:, f_dofs]
            K_fp = K_sp[f_dofs, :][:, p_dofs]
            rhs = -(K_fp @ u_p)
            diag_vals = K_ff.diagonal()
            diag_scale = float(np.mean(diag_vals)) if len(diag_vals) > 0 else 1.0
            reg = 1e-9 * max(diag_scale, 1.0)
            u_f = _spsolve(K_ff + reg * _sp.eye(len(f_dofs), format="csc"), rhs)
            u[f_dofs] = u_f
            rhs_norm = float(np.linalg.norm(rhs))
            if rhs_norm > 1e-12:
                residual = float(np.linalg.norm(K_ff @ u_f - rhs) / rhs_norm)
        f_full = K_sp @ u
    else:
        K = np.zeros((ndof, ndof), dtype=np.float64)
        for e_idx, (i, j) in enumerate(e_valid):
            ke = ke_blocks[e_idx]
            i3, j3 = 3 * i, 3 * j
            K[i3:i3 + 3, i3:i3 + 3] += ke
            K[j3:j3 + 3, j3:j3 + 3] += ke
            K[i3:i3 + 3, j3:j3 + 3] -= ke
            K[j3:j3 + 3, i3:i3 + 3] -= ke
        if len(f_dofs) > 0:
            K_ff = K[np.ix_(f_dofs, f_dofs)]
            K_fp = K[np.ix_(f_dofs, p_dofs)]
            rhs = -(K_fp @ u_p)
            diag_scale = float(np.mean(np.diag(K_ff))) if len(f_dofs) > 0 else 1.0
            reg = 1e-9 * max(diag_scale, 1.0)
            u_f = np.linalg.solve(K_ff + reg * np.eye(len(f_dofs)), rhs)
            u[f_dofs] = u_f
            rhs_norm = float(np.linalg.norm(rhs))
            if rhs_norm > 1e-12:
                residual = float(np.linalg.norm(K_ff @ u_f - rhs) / rhs_norm)
        f_full = K @ u

    top_axis_dofs = np.array([3 * int(node) + axis for node in top_nodes], dtype=int)
    react_force = float(-np.sum(f_full[top_axis_dofs]))
    k_eff = react_force / delta

    # Exact axial stresses per strut: sigma_e = E * (d . (u_j - u_i)) / L_e
    u_nodes = u.reshape(n, 3)
    du = u_nodes[edges[:, 1]] - u_nodes[edges[:, 0]]
    axial_strain = np.sum(dirs * du, axis=1) / np.maximum(lengths, 1e-12)
    stresses = youngs_modulus * axial_strain
    abs_stress = np.abs(stresses)
    active = abs_stress[abs_stress > 1e-9]
    mean_s = float(np.mean(active)) if len(active) > 0 else 0.0
    max_s = float(np.max(abs_stress)) if len(abs_stress) > 0 else 0.0
    scf = max_s / max(mean_s, 1e-12)
    stress_cv = float(np.std(active) / max(mean_s, 1e-12)) if len(active) > 0 else 0.0
    strain_energy = 0.5 * float(u @ f_full)

    return {
        "k_eff": k_eff,
        "react_force": react_force,
        "max_stress": max_s,
        "mean_stress": mean_s,
        "scf": scf,
        "stress_cv": stress_cv,
        "strain_energy": strain_energy,
        "residual": residual,
    }


def evaluate_triaxial_fea(
    coords: np.ndarray,
    edges: np.ndarray,
    classes: np.ndarray,
    k_classes: int,
    target_volume: float | None = None,
) -> Dict[str, float]:
    """Evaluates mean stiffness, peak stress, SCF, and triaxial isotropy across X, Y, Z."""
    _, areas, vol = strut_areas_from_classes(
        coords, edges, classes, k_classes, target_volume=target_volume
    )
    axis_res = [solve_uniaxial_compression_fea(coords, edges, areas, axis=ax) for ax in (0, 1, 2)]
    k_vals = [r["k_eff"] for r in axis_res]
    isotropy = min(k_vals) / max(max(k_vals), 1e-12)
    return {
        "volume": vol,
        "k_eff_mean": float(np.mean(k_vals)),
        "specific_stiffness": float(np.mean(k_vals) / max(vol, 1e-12)),
        "max_stress_mean": float(np.mean([r["max_stress"] for r in axis_res])),
        "scf_mean": float(np.mean([r["scf"] for r in axis_res])),
        "stress_cv_mean": float(np.mean([r["stress_cv"] for r in axis_res])),
        "isotropy_ratio": isotropy,
        "max_residual": float(max(r["residual"] for r in axis_res)),
    }


def benchmark_shape_fea(
    st: omni.UniversalStructure,
    random_trials: int = 30,
) -> Dict[str, object]:
    """
    Controlled iso-mass, iso-composition FEA comparison on the exact same geometry & connectivity:
      1. OmniFp v2.2 (Korobov-Galois / Plastic-rho3 + exact quota + 2-Opt)
      2. Equal-composition Random graded trusses (mean, std, 95% CI, empirical p-value, Cohen's d)
      3. Equal-composition Lamellar (111) C*_23 graded truss
    """
    edges = extract_edges(st.adj)
    omni_res = evaluate_triaxial_fea(st.coords, edges, st.classes_k, st.k_classes)
    ref_vol = omni_res["volume"]

    rng = np.random.default_rng(2026)
    rand_runs = []
    for _ in range(random_trials):
        perm = rng.permutation(st.classes_k)
        rand_runs.append(
            evaluate_triaxial_fea(st.coords, edges, perm, st.k_classes, target_volume=ref_vol)
        )

    lamellar_raw = ((st.lattice_idx[:, 0] + st.lattice_idx[:, 1] + st.lattice_idx[:, 2] + 13) % st.prime) % st.k_classes
    lamellar_bal = omni.rebalance_exact_quota(lamellar_raw, st.adj, st.sdf_vals, k=st.k_classes)
    lamellar_res = evaluate_triaxial_fea(st.coords, edges, lamellar_bal, st.k_classes, target_volume=ref_vol)

    rand_k = np.array([r["specific_stiffness"] for r in rand_runs])
    rand_scf = np.array([r["scf_mean"] for r in rand_runs])
    rand_smax = np.array([r["max_stress_mean"] for r in rand_runs])
    rand_iso = np.array([r["isotropy_ratio"] for r in rand_runs])

    k_mean = float(rand_k.mean())
    k_std = float(rand_k.std(ddof=1)) if len(rand_k) > 1 else 0.0
    k_ci95 = 1.96 * k_std / math.sqrt(max(len(rand_k), 1))
    # One-sided empirical permutation p-value: P(random K/M >= Omni K/M)
    p_val_stiff = float((1 + np.sum(rand_k >= omni_res["specific_stiffness"])) / (len(rand_k) + 1))
    # One-sided empirical permutation p-value: P(random sigma_max <= Omni sigma_max)
    p_val_stress = float((1 + np.sum(rand_smax <= omni_res["max_stress_mean"])) / (len(rand_smax) + 1))
    cohen_d_stiff = (omni_res["specific_stiffness"] - k_mean) / max(k_std, 1e-12)

    stiff_gain_pct = 100.0 * (omni_res["specific_stiffness"] - k_mean) / max(k_mean, 1e-12)
    stress_red_pct = 100.0 * (float(rand_smax.mean()) - omni_res["max_stress_mean"]) / max(float(rand_smax.mean()), 1e-12)
    stiff_vs_lamellar_pct = 100.0 * (omni_res["specific_stiffness"] - lamellar_res["specific_stiffness"]) / max(lamellar_res["specific_stiffness"], 1e-12)

    return {
        "name": st.name,
        "lattice": st.lattice_type,
        "nodes": int(len(st.coords)),
        "struts": int(len(edges)),
        "random_trials": int(random_trials),
        "omni_specific_stiffness": round(omni_res["specific_stiffness"], 4),
        "random_specific_stiffness_mean": round(k_mean, 4),
        "random_specific_stiffness_std": round(k_std, 4),
        "random_specific_stiffness_ci95": round(k_ci95, 4),
        "lamellar_specific_stiffness": round(lamellar_res["specific_stiffness"], 4),
        "stiffness_vs_random_pct": round(stiff_gain_pct, 2),
        "stiffness_p_value": round(p_val_stiff, 4),
        "stiffness_cohen_d": round(cohen_d_stiff, 2),
        "stiffness_vs_lamellar_pct": round(stiff_vs_lamellar_pct, 2),
        "omni_max_stress": round(omni_res["max_stress_mean"], 3),
        "random_max_stress_mean": round(float(rand_smax.mean()), 3),
        "peak_stress_reduction_vs_random_pct": round(stress_red_pct, 2),
        "stress_p_value": round(p_val_stress, 4),
        "omni_scf": round(omni_res["scf_mean"], 3),
        "random_scf_mean": round(float(rand_scf.mean()), 3),
        "omni_isotropy": round(omni_res["isotropy_ratio"], 4),
        "random_isotropy_mean": round(float(rand_iso.mean()), 4),
        "lamellar_isotropy": round(lamellar_res["isotropy_ratio"], 4),
        "max_equilibrium_residual": float(f"{omni_res['max_residual']:.2e}"),
    }


def run_fea_suite(as_json: bool = False, random_trials: int = 30) -> List[Dict[str, object]]:
    # Mechanically rigid 3D space-truss geometries (FCC, BCC, and Conformal Fibonacci+Pi / Plastic-rho3)
    suite = [
        omni.build_by_shape_name("sphere", lattice="FCC", radius=2.8, k_classes=5),
        omni.build_by_shape_name("fib_sphere", radius=3.0, k_classes=5),
        omni.build_by_shape_name("plastic_sphere", radius=3.0, k_classes=5),
        omni.build_by_shape_name("fib_cylinder", radius=3.2, k_classes=5),
        omni.build_by_shape_name("cylinder", lattice="FCC", radius=3.0, k_classes=5),
        omni.build_by_shape_name("cube", lattice="FCC", radius=2.2, k_classes=5),
    ]
    results = [benchmark_shape_fea(st, random_trials=random_trials) for st in suite]
    if as_json:
        print(json.dumps(results, indent=2))
        return results

    print(
        f"{'Forma / Rede':<16} | {'Nós':>4} | {'Hast':>4} | {'K/M Omni':>8} | {'K/M Rand±CI':>13} | "
        f"{'ΔK Rand':>8} | {'p(K)':>6} | {'σ_max Δ%':>8} | {'p(σ)':>6} | {'Iso Omni':>8} | {'Resíduo':>8}"
    )
    print("-" * 124)
    for r in results:
        rand_str = f"{r['random_specific_stiffness_mean']:.3f}±{r['random_specific_stiffness_ci95']:.3f}"
        print(
            f"{r['name']:<16} | {r['nodes']:>4d} | {r['struts']:>4d} | "
            f"{r['omni_specific_stiffness']:>8.3f} | {rand_str:>13} | "
            f"{r['stiffness_vs_random_pct']:>+7.2f}% | {r['stiffness_p_value']:>6.4f} | "
            f"{r['peak_stress_reduction_vs_random_pct']:>+7.2f}% | {r['stress_p_value']:>6.4f} | "
            f"{r['omni_isotropy']:>8.4f} | {r['max_equilibrium_residual']:>8.1e}"
        )
    return results


def main() -> None:
    parser = argparse.ArgumentParser(description="3D Direct-Stiffness FEA Benchmark for OmniFp Trusses")
    parser.add_argument("--trials", type=int, default=30, help="Number of random iso-mass baseline trials (default 30)")
    parser.add_argument("--json", action="store_true", help="Output JSON")
    args = parser.parse_args()
    run_fea_suite(as_json=args.json, random_trials=args.trials)


if __name__ == "__main__":
    main()
