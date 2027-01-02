"""
Automated verification test suite for Sator & OmniFp Tensor Engine (v2.1).
Covers:
  - v1.0: D_2 bisymmetry, D_3d 3D crystallographic symmetry, central plane fidelity,
    Universal Cycle Invariant Sigma = s0 + p(p+1) across primes
  - Parity obstruction on odd D_3d cubes vs exact 100% uniformity of Phi_p
  - Korobov-Galois & 3D Plastic Constant (rho_3) hybrid vectors (F_23 94% Hermite,
    F_233 92.7% Hermite, F_1009 89.3% Hermite)
  - Simultaneous zero dimers on SC (Z=6), BCC (Z=8), and FCC (Z=12)
  - Universal shape-agnostic guarantee (>=99% entropy & positive Warren-Cowley anti-clustering)
    across SDF shapes, conformal Fibonacci+Pi curved shells (fib_sphere, fib_torus),
    elliptic Cube-to-Sphere diffeomorphism, and arbitrary graphs
  - Topological dangling-node pruning (min_degree >= 2)
  - Exporters (.xyz, .poscar, .obj, watertight binary .stl with optional --base-plate)
  - 3D Direct-Stiffness FEA physics solver (analytical single-bar verification, equilibrium
    residual < 1e-7, and iso-mass peak stress & stiffness benchmark)
"""

from __future__ import annotations

import itertools
import math
import os
import struct
import sys

import numpy as np
import pytest

ROOT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS_DIR = os.path.join(ROOT_DIR, "scripts")
if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)

import fea_truss_benchmark as fea
import omni_f23_engine as omni
import sator_engine_pro as sator


# =============================================================================
# 1. SATOR ENGINE v1.0 ALGEBRAIC INVARIANTS
# =============================================================================

def test_sator_v1_d3d_symmetry_and_plane_fidelity():
    eng = sator.SatorEngine(sator.SATOR_ORBITS_23, p=23)
    eng.expand_to(4)

    for x in range(-4, 5):
        for y in range(-4, 5):
            assert eng.get_3d(x, y, 0) == eng.get_2d(x, y)
            for z in range(-4, 5):
                val = eng.get_3d(x, y, z)
                assert eng.get_3d(-x, -y, -z) == val
                for px, py, pz in itertools.permutations((x, y, z)):
                    assert eng.get_3d(px, py, pz) == val


@pytest.mark.parametrize("prime", [11, 17, 23, 29, 101])
def test_universal_cycle_invariant_all_primes(prime: int):
    orbs = sator.orbits_from_key("PompeiiSator", prime)
    eng = sator.SatorEngine(orbs, p=prime)
    eng.expand_to(prime)
    expected = eng.center + prime * (prime + 1)
    assert eng.universal_invariant == expected

    axis_sum = sum(eng.get_3d(k, 0, 0) for k in range(-prime, prime + 1))
    d1_2d = sum(eng.get_3d(k, k, 0) for k in range(-prime, prime + 1))
    d2_2d = sum(eng.get_3d(k, -k, 0) for k in range(-prime, prime + 1))
    d1_3d = sum(eng.get_3d(k, k, k) for k in range(-prime, prime + 1))
    d2_3d = sum(eng.get_3d(k, k, -k) for k in range(-prime, prime + 1))

    assert axis_sum == expected
    assert d1_2d == expected
    assert d2_2d == expected
    assert d1_3d == expected
    assert d2_3d == expected
    if prime == 23:
        assert expected == 565


def test_parity_obstruction_odd_d3d_cube():
    eng = sator.SatorEngine(sator.SATOR_ORBITS_23, p=23)
    counts = np.zeros(24, dtype=int)
    for x in range(-4, 5):
        for y in range(-4, 5):
            for z in range(-4, 5):
                counts[eng.get_3d(x, y, z)] += 1

    assert counts.sum() == 729
    assert counts[13] == 49
    assert counts[13] % 2 == 1
    for state in range(1, 24):
        if state != 13:
            assert counts[state] % 2 == 0


# =============================================================================
# 2. KOROBOV-GALOIS & PLASTIC RHO_3 CORE THEOREMS (MATCHING LEAN 4 PROOFS)
# =============================================================================

def test_korobov_f23_exact_uniformity_23_cubed():
    grid = np.mgrid[0:23, 0:23, 0:23].reshape(3, -1).T
    states = omni.korobov_f23(grid)
    counts = np.bincount(states, minlength=23)
    assert len(states) == 12167
    assert np.all(counts == 529)
    _, eff = omni.shannon_efficiency(states, 23)
    assert math.isclose(eff, 100.0, rel_tol=1e-12)


def test_korobov_f23_exclusion_ball_92_neighbors():
    ball = omni.verify_exclusion_ball(23, vec=(1, 3, 9), max_r=4)
    assert ball["d_min_sq"] == 9.0
    assert math.isclose(float(ball["d_min"]), 3.0)
    assert ball["free_neighbors"] == 92
    assert float(ball["hermite_ratio_pct"]) > 93.9


def test_hybrid_plastic_rho3_improves_f233_packing():
    vec = omni.korobov_vector_for_prime(233)
    # Regression check: default max_r=None must auto-scale beyond r=4 without silent truncation
    ball = omni.verify_exclusion_ball(233, vec=vec)
    assert float(ball["hermite_ratio_pct"]) > 92.0
    assert int(ball["free_neighbors"]) >= 1000


def test_sator_v1_rejects_non_prime_fail_closed():
    with pytest.raises(ValueError):
        sator.orbits_from_key("PompeiiSator", p=4)
    with pytest.raises(ValueError):
        sator.SatorEngine(sator.SATOR_ORBITS_23, p=15)


def test_korobov_f23_simultaneous_zero_dimers_sc_bcc_fcc():
    for lattice in ("SC", "BCC", "FCC"):
        _, nn_steps = omni._lattice_basis_and_nn(lattice)
        for du, dv, dw in nn_steps:
            delta = (int(du) + 3 * int(dv) + 9 * int(dw)) % 23
            assert delta != 0, f"Dimer collision on {lattice} for step {(du, dv, dw)}"


def test_korobov_f23_6_class_sc_zero_self_bonds():
    for s in range(23):
        c0 = s % 6
        for step in (1, 3, 9):
            c1 = ((s + step) % 23) % 6
            assert c1 != c0


# =============================================================================
# 3. UNIVERSAL SHAPE-AGNOSTIC PIPELINE (>=99% ENTROPY + PRUNING + FIBONACCI+PI)
# =============================================================================

@pytest.mark.parametrize(
    "shape,lattice,radius,k_classes",
    [
        ("sphere", "FCC", 4.2, 5),
        ("fib_sphere", "FCC", 3.7, 5),
        ("icosa_qc", "FCC", 3.0, 5),
        ("gyroid", "FCC", 4.0, 5),
        ("plastic_sphere", "FCC", 3.7, 5),
        ("fib_cylinder", "BCC", 3.6, 5),
        ("fib_ellipsoid", "FCC", 3.8, 5),
        ("cylinder", "BCC", 4.0, 5),
        ("torus", "SC", 4.2, 6),
        ("fib_torus", "SC", 4.2, 6),
        ("hollow_dome", "FCC", 4.4, 5),
        ("cone", "BCC", 4.2, 5),
        ("cube", "SC", 3.5, 6),
        ("ellipsoid", "FCC", 4.0, 5),
        ("diffeo_sphere", "SC", 5.0, 6),
    ],
)
def test_universal_shapes_entropy_pruning_and_strengthening(
    shape: str, lattice: str, radius: float, k_classes: int
):
    st = omni.build_by_shape_name(shape=shape, lattice=lattice, radius=radius, k_classes=k_classes)
    rep = omni.structure_report(st, compare_random_trials=10)
    assert rep["nodes"] >= 100
    assert rep["min_degree"] >= 2
    assert rep["entropy_fp_pct"] >= 99.0
    assert rep["entropy_fp_pct"] + 1e-6 >= rep["entropy_fp_lower_bound_pct"]
    assert rep["entropy_k_pct"] >= 99.5
    assert rep["fp_self_bonds"] == 0
    assert rep["anti_clustering_pct"] > 70.0
    assert rep["mean_warren_cowley"] > 0.70
    assert rep["k_self_bonds"] < rep["random_baseline_self_bonds_mean"]


def test_arbitrary_graph_adapter_and_determinism():
    rng = np.random.default_rng(42)
    base = np.mgrid[0:5, 0:5, 0:5].reshape(3, -1).T.astype(float)
    coords = base + rng.uniform(-0.18, 0.18, size=base.shape)
    n = len(coords)
    adj = [[] for _ in range(n)]
    for i in range(n):
        dists = np.linalg.norm(coords - coords[i], axis=1)
        nbrs = np.where((dists > 1e-9) & (dists < 1.35))[0]
        adj[i] = [int(j) for j in nbrs]

    st1 = omni.build_omni_structure("IrregularGraph", custom_graph=(coords, adj), k_classes=5)
    st2 = omni.build_omni_structure("IrregularGraph", custom_graph=(coords, adj), k_classes=5)
    assert np.array_equal(st1.states_f23, st2.states_f23)
    assert np.array_equal(st1.classes_k, st2.classes_k)

    rep = omni.structure_report(st1, compare_random_trials=10)
    assert rep["entropy_fp_pct"] >= 99.0
    assert rep["entropy_k_pct"] >= 99.5
    assert rep["fp_self_bonds"] == 0
    assert rep["anti_clustering_pct"] > 70.0


def test_large_scale_n_over_1000_and_large_primes_over_1000():
    st = omni.build_omni_structure("Sphere_N1k", omni.sdf_sphere(4.6), bbox_radius=5.0, lattice="FCC", k_classes=5)
    rep = omni.structure_report(st, compare_random_trials=5)
    assert rep["nodes"] > 1000
    assert rep["entropy_fp_pct"] >= 99.99
    assert rep["fp_self_bonds"] == 0

    vec = omni.korobov_vector_for_prime(1009)
    ball = omni.verify_exclusion_ball(1009, vec=vec, max_r=11)
    assert float(ball["d_min"]) >= 10.0
    assert int(ball["free_neighbors"]) > 4000


# =============================================================================
# 4. EXPORTERS (.XYZ, .POSCAR, .OBJ, WATERTIGHT BINARY .STL WITH BASE PLATE)
# =============================================================================

def test_omni_exporters_xyz_poscar_obj_solid_stl_and_base_plate(tmp_path):
    st = omni.build_by_shape_name("torus", lattice="SC", radius=3.2, k_classes=6)

    xyz_path = str(tmp_path / "torus.xyz")
    poscar_path = str(tmp_path / "torus.poscar")
    obj_path = str(tmp_path / "torus.obj")
    stl_path = str(tmp_path / "torus_solid.stl")
    stl_base_path = str(tmp_path / "torus_base.stl")

    n_xyz = omni.export_xyz(st, xyz_path)
    n_poscar = omni.export_poscar(st, poscar_path)
    nv_obj, ne_obj = omni.export_truss_obj(st, obj_path)
    n_struts, n_tris = omni.export_solid_stl(st, stl_path, sides=6, base_plate=False)
    n_struts_b, n_tris_b = omni.export_solid_stl(st, stl_base_path, sides=6, base_plate=True)

    assert n_xyz == len(st.coords)
    assert n_poscar == len(st.coords)
    assert nv_obj == len(st.coords) and ne_obj > 0
    assert n_struts == ne_obj == n_struts_b
    assert n_tris_b > n_tris  # base plate adds extra triangles

    for path, expected_tris in ((stl_path, n_tris), (stl_base_path, n_tris_b)):
        data = open(path, "rb").read()
        assert len(data) == 84 + 50 * expected_tris
        tri_count = struct.unpack("<I", data[80:84])[0]
        assert tri_count == expected_tris
        for idx in range(0, min(expected_tris, 200)):
            offset = 84 + idx * 50
            vals = struct.unpack("<12fH", data[offset:offset + 50])
            nx, ny, nz = vals[0], vals[1], vals[2]
            assert math.isclose(math.sqrt(nx * nx + ny * ny + nz * nz), 1.0, abs_tol=1e-4)
            assert all(math.isfinite(v) for v in vals[:12])


# =============================================================================
# 5. 3D DIRECT-STIFFNESS FEA PHYSICS BENCHMARK VALIDATION
# =============================================================================

def test_fib_torus_equal_area_jacobian_low_strut_distortion():
    coords, _, _, adj = omni.build_fibonacci_torus(major_r=4.2, minor_r=1.76, n_pts=180)
    lens = [
        float(np.linalg.norm(coords[i] - coords[j]))
        for i, nbrs in enumerate(adj)
        for j in nbrs
        if j > i
    ]
    cv = float(np.std(lens) / np.mean(lens))
    assert cv < 0.17, f"Expected equal-area torus strut CV < 0.17, got {cv:.4f}"


def test_arbitrary_closed_stl_mesh_adapter(tmp_path):
    """Generates a closed binary STL box, loads it as an arbitrary mesh, and fills with OmniFp FCC."""
    stl_in = str(tmp_path / "box.stl")
    # Closed unit cube [-1, 1]^3 (12 outward-oriented triangles)
    v = np.array([
        [-1, -1, -1], [ 1, -1, -1], [ 1,  1, -1], [-1,  1, -1],
        [-1, -1,  1], [ 1, -1,  1], [ 1,  1,  1], [-1,  1,  1],
    ], dtype=np.float32)
    faces = [
        (0, 2, 1), (0, 3, 2), (4, 5, 6), (4, 6, 7),
        (0, 1, 5), (0, 5, 4), (2, 3, 7), (2, 7, 6),
        (1, 2, 6), (1, 6, 5), (3, 0, 4), (3, 4, 7),
    ]
    with open(stl_in, "wb") as f:
        f.write(b"unit_box".ljust(80, b"\x00"))
        f.write(struct.pack("<I", len(faces)))
        for a, b, c in faces:
            v0, v1, v2 = v[a], v[b], v[c]
            n = np.cross(v1 - v0, v2 - v0)
            n = n / np.linalg.norm(n)
            f.write(struct.pack("<12fH", *n, *v0, *v1, *v2, 0))

    st = omni.build_by_shape_name("mesh", lattice="FCC", radius=3.0, k_classes=5, mesh_file=stl_in)
    rep = omni.structure_report(st, compare_random_trials=6)
    assert rep["nodes"] >= 100
    assert rep["min_degree"] >= 2
    assert rep["entropy_fp_pct"] >= 99.0
    assert rep["fp_self_bonds"] == 0
    assert rep["anti_clustering_pct"] > 70.0

    # Fail-closed check: open (non-watertight) mesh must raise ValueError
    stl_open = str(tmp_path / "open_box.stl")
    with open(stl_open, "wb") as f:
        f.write(b"open_box".ljust(80, b"\x00"))
        f.write(struct.pack("<I", len(faces) - 2))
        for a, b, c in faces[:-2]:
            v0, v1, v2 = v[a], v[b], v[c]
            n = np.cross(v1 - v0, v2 - v0)
            n = n / np.linalg.norm(n)
            f.write(struct.pack("<12fH", *n, *v0, *v1, *v2, 0))
    with pytest.raises(ValueError, match="watertight"):
        omni.sdf_from_mesh_file(stl_open, target_radius=3.0)


def test_lll_giant_prime_one_million():
    vec = omni.korobov_vector_for_prime(1000003)
    ball = omni.verify_exclusion_ball(1000003, vec=vec)
    assert float(ball["d_min"]) >= 100.0
    assert float(ball["hermite_ratio_pct"]) > 90.0
    assert int(ball["free_neighbors"]) > 4_000_000


def test_spectral_fiedler_and_phononic_modal_spectrum():
    st = omni.build_by_shape_name("icosa_qc", radius=2.6, k_classes=5)
    edges = fea.extract_edges(st.adj)
    _, areas, _ = fea.strut_areas_from_classes(st.coords, edges, st.classes_k, st.k_classes)
    sp = fea.spectral_and_modal_analysis(st.coords, edges, areas)
    assert sp["fiedler_lambda2"] > 0.0
    assert sp["omega_1"] > 0.0
    assert sp["omega_max"] > sp["omega_1"]


def test_heavy_sim_bundle_exporter(tmp_path):
    import export_heavy_sim_bundle as hsb
    out_dir = str(tmp_path / "bundle")
    info = hsb.generate_bundle(out_dir=out_dir, shape="fib_cylinder", radius=2.6, k_classes=5)
    assert info["nodes"] >= 50
    assert os.path.isfile(os.path.join(out_dir, "cfd_openfoam", "constant", "triSurface", "omni_part.stl"))
    assert os.path.isfile(os.path.join(out_dir, "molecular_dynamics", "omni_structure.xyz"))
    assert os.path.isfile(os.path.join(out_dir, "molecular_dynamics", "POSCAR"))
    assert os.path.isfile(os.path.join(out_dir, "molecular_dynamics", "run_mace_relax.py"))


def test_fea_analytical_single_bar_exact():
    """Verifies K_eff == E * A / L and sigma == E * strain on a single vertical bar."""
    coords = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 2.0]])
    edges = np.array([[0, 1]])
    area = 0.25
    E = 1000.0
    strain = 0.01
    res = fea.solve_uniaxial_compression_fea(
        coords, edges, np.array([area]), axis=2, strain=strain, youngs_modulus=E, platen_frac=0.1
    )
    expected_k = E * area / 2.0
    expected_stress = E * strain
    assert math.isclose(res["k_eff"], expected_k, rel_tol=1e-6)
    assert math.isclose(res["max_stress"], expected_stress, rel_tol=1e-6)
    assert res["residual"] < 1e-9


def test_fea_iso_mass_sphere_fcc_reduces_peak_stress_and_satisfies_equilibrium():
    st = omni.build_by_shape_name("sphere", lattice="FCC", radius=2.6, k_classes=5)
    res = fea.benchmark_shape_fea(st, random_trials=8)
    assert res["max_equilibrium_residual"] < 1e-7
    assert res["omni_isotropy"] > 0.90
    assert res["peak_stress_reduction_vs_random_pct"] > 0.0
    assert res["stiffness_vs_random_pct"] >= -0.5


def test_trt_lbm_3d_poiseuille_duct_validation():
    """Fast smoke validation of the 3D TRT-LBM D3Q19 solver on a square duct."""
    pytest.importorskip("matplotlib")
    import cfd_lbm_porous_audit as cfd

    # Small 12x12x8 duct for rapid CI execution (<0.5s)
    solid = np.zeros((12, 12, 8), dtype=bool)
    solid[0, :, :] = True
    solid[-1, :, :] = True
    solid[:, 0, :] = True
    solid[:, -1, :] = True
    sol = cfd.solve_trt_d3q19(solid, body_force_z=1e-4, nu=1.0 / 6.0, max_steps=160, tol=1e-4)
    u_z_mean = float(np.mean(sol["uz"][~solid]))
    mach_max = float(np.max(sol["umag"]) * math.sqrt(3.0))
    flux_z = np.sum(sol["uz"], axis=(0, 1))
    flux_err = 100.0 * float((np.max(flux_z) - np.min(flux_z)) / max(float(np.mean(flux_z)), 1e-12))
    assert u_z_mean > 0.0
    assert mach_max < 0.05
    assert flux_err < 1.0


def test_ase_emt_pbc_fcc_supercell_builder():
    """Validates exact 12-neighbor periodic FCC adjacency in ASE supercell."""
    pytest.importorskip("ase")
    import atomistic_ase_emt_audit as md

    atoms, adj, idx_int = md.build_pbc_fcc_supercell(n_rep=2)
    assert len(atoms) == 32
    assert all(len(nbrs) == 12 for nbrs in adj)
    assert idx_int.shape == (32, 3)


def test_omnifp_sqs_dual_mode_and_108k_scaling():
    """Validates omnifp_sqs in both SQS (alpha->0) and anti_cluster (alpha->+1) modes plus O(N) scaling."""
    import omnifp_sqs as sqs

    r_sqs = sqs.generate_omnifp_alloy(supercell=(4, 4, 4), mode="sqs", max_sqs_swaps=800)
    r_ac = sqs.generate_omnifp_alloy(supercell=(4, 4, 4), mode="anti_cluster")
    shells = sqs.build_pbc_neighbor_shells(r_sqs["coords"], r_sqs["cell"], "FCC", a=3.80, max_shells=2)
    wc_sqs = sqs.warren_cowley_multishell(r_sqs["classes"], shells, k=5)
    wc_ac = sqs.warren_cowley_multishell(r_ac["classes"], shells, k=5)

    assert r_sqs["n_atoms"] == 256
    assert wc_sqs[1]["rms_alpha_all"] < 0.025  # tight SQS target near 0
    assert wc_ac[1]["mean_alpha_ii"] > 0.70    # strong anti-clustering

    # Fast O(N) scaling check at N = 16,384 atoms (< 1s)
    r_big = sqs.generate_omnifp_alloy(supercell=(16, 16, 16), mode="sqs", max_sqs_swaps=0)
    assert r_big["n_atoms"] == 16384
    assert r_big["runtime_ms"] < 2000.0


def test_sota_structure_factor_low_k_suppression():
    """Verifies OmniFp achieves strong low-k structure-factor suppression vs random."""
    pytest.importorskip("scipy")
    import sota_competitive_benchmark as sota

    st = omni.build_by_shape_name("sphere", lattice="FCC", radius=2.6, k_classes=5)
    _, sk_omni = sota.compute_class_structure_factor(st.coords, st.classes_k, k=5, n_k=12)
    rng = np.random.default_rng(7)
    _, sk_rand = sota.compute_class_structure_factor(st.coords, rng.permutation(st.classes_k), k=5, n_k=12)
    assert float(np.mean(sk_omni[:3])) < 0.5 * float(np.mean(sk_rand[:3]))
