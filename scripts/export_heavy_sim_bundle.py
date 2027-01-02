"""
export_heavy_sim_bundle.py — Exports ready-to-run external simulation bundles for:
  1. CFD (OpenFOAM / Navier-Stokes porous flow): watertight .STL + OpenFOAM case skeleton
  2. Molecular Dynamics / MLIPs (LAMMPS & MACE-MP-0 / ASE): Extended .XYZ + VASP POSCAR + scripts

Runs 100% locally (0 AI tokens). Explicitly warns the user about external disk/RAM requirements
before generating the bundle.
"""

from __future__ import annotations

import argparse
import os
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import omni_f23_engine as omni


WARNING_BANNER = """
================================================================================
  AVISO IMPORTANTE — SIMULAÇÕES PESADAS (CFD OpenFOAM & MACE / LAMMPS)
================================================================================
  * Cota de tokens de IA: ZERO (0 tokens) — roda 100% offline no seu PC.
  * Este gerador cria apenas os arquivos de entrada leves (~2-15 MB).
  * PORÉM, ao EXECUTAR as simulações externas com os arquivos gerados:
      - CFD (OpenFOAM / Navier-Stokes): exige ~1,5 GB de instalação e pode
        gerar de 2 GB a 20 GB de dados de malha e escoamento no disco (16 GB RAM).
      - Dinâmica Molecular (MACE-MP-0 / PyTorch / LAMMPS): exige ~2,5-4,0 GB
        de bibliotecas e pode gerar de 500 MB a 5 GB de trajetórias atômicas.
================================================================================
"""


def generate_bundle(
    out_dir: str,
    shape: str = "fib_cylinder",
    lattice: str = "FCC",
    radius: float = 3.2,
    k_classes: int = 5,
    prime: int = 23,
) -> dict:
    cfd_dir = os.path.join(out_dir, "cfd_openfoam")
    tri_dir = os.path.join(cfd_dir, "constant", "triSurface")
    sys_dir = os.path.join(cfd_dir, "system")
    zero_dir = os.path.join(cfd_dir, "0")
    md_dir = os.path.join(out_dir, "molecular_dynamics")

    for d in (tri_dir, sys_dir, zero_dir, md_dir):
        os.makedirs(d, exist_ok=True)

    st = omni.build_by_shape_name(
        shape=shape, lattice=lattice, radius=radius, k_classes=k_classes, prime=prime
    )
    rep = omni.structure_report(st, compare_random_trials=5)

    # 1. CFD outputs: watertight STL + OpenFOAM starter files
    stl_path = os.path.join(tri_dir, "omni_part.stl")
    n_struts, n_tris = omni.export_solid_stl(st, stl_path, scale_mm=8.0, sides=8, base_plate=False)

    with open(os.path.join(sys_dir, "controlDict"), "w", encoding="utf-8") as f:
        f.write(
            "FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }\n"
            "application     simpleFoam;\n"
            "startFrom       startTime;\n"
            "startTime       0;\n"
            "stopAt          endTime;\n"
            "endTime         500;\n"
            "deltaT          1;\n"
            "writeControl    timeStep;\n"
            "writeInterval   100;\n"
        )

    with open(os.path.join(zero_dir, "U"), "w", encoding="utf-8") as f:
        f.write(
            "FoamFile { version 2.0; format ascii; class volVectorField; object U; }\n"
            "dimensions      [0 1 -1 0 0 0 0];\n"
            "internalField   uniform (0 0 0.05);\n"
            "boundaryField {\n"
            "  inlet  { type fixedValue; value uniform (0 0 0.05); }\n"
            "  outlet { type zeroGradient; }\n"
            "  walls  { type noSlip; }\n"
            "}\n"
        )

    with open(os.path.join(zero_dir, "p"), "w", encoding="utf-8") as f:
        f.write(
            "FoamFile { version 2.0; format ascii; class volScalarField; object p; }\n"
            "dimensions      [0 2 -2 0 0 0 0];\n"
            "internalField   uniform 0;\n"
            "boundaryField {\n"
            "  inlet  { type zeroGradient; }\n"
            "  outlet { type fixedValue; value uniform 0; }\n"
            "  walls  { type zeroGradient; }\n"
            "}\n"
        )

    with open(os.path.join(cfd_dir, "rodar_openfoam.sh"), "w", encoding="utf-8") as f:
        f.write(
            "#!/usr/bin/env bash\n"
            "set -e\n"
            "echo '[AVISO] Esta simulacao CFD OpenFOAM pode gerar 2 GB a 20 GB em disco.'\n"
            "echo 'Certifique-se de ter OpenFOAM instalado (source /opt/openfoam*/etc/bashrc).'\n"
            "surfaceCheck constant/triSurface/omni_part.stl\n"
            "echo 'Proximo passo: gerar blockMeshDict ao redor do bounding box do STL e rodar snappyHexMesh -overwrite && simpleFoam'\n"
        )

    # 2. Molecular Dynamics outputs: .XYZ + POSCAR + MACE script + LAMMPS input
    xyz_path = os.path.join(md_dir, "omni_structure.xyz")
    poscar_path = os.path.join(md_dir, "POSCAR")
    omni.export_xyz(st, xyz_path)
    omni.export_poscar(st, poscar_path)

    with open(os.path.join(md_dir, "run_mace_relax.py"), "w", encoding="utf-8") as f:
        f.write(
            '"""Relaxacao atomica com MACE-MP-0 (requer: pip install ase torch mace-torch)."""\n'
            "from ase.io import read\n"
            "from ase.optimize import BFGS\n"
            "from mace.calculators import mace_mp\n\n"
            'atoms = read("omni_structure.xyz")\n'
            'atoms.calc = mace_mp(model="medium", dispersion=False, default_dtype="float32")\n'
            "e_init = atoms.get_potential_energy()\n"
            'print(f"Energia inicial: {e_init:.4f} eV ({e_init/len(atoms):.5f} eV/atomo)")\n'
            'opt = BFGS(atoms, trajectory="mace_relax.traj")\n'
            "opt.run(fmax=0.05, steps=50)\n"
            "e_fin = atoms.get_potential_energy()\n"
            'print(f"Energia final:   {e_fin:.4f} eV ({e_fin/len(atoms):.5f} eV/atomo)")\n'
        )

    with open(os.path.join(md_dir, "in.lammps_omni"), "w", encoding="utf-8") as f:
        f.write(
            "# Deck inicial LAMMPS para estrutura OmniFp (converta POSCAR -> data com ASE/OVITO)\n"
            "units           metal\n"
            "boundary        p p p\n"
            "atom_style      atomic\n"
            "# read_data     omni_lammps.data\n"
            "# pair_style    eam/alloy\n"
            "# pair_coeff    * * seu_potencial.eam.alloy Ti V Cr Nb Mo\n"
            "thermo          50\n"
            "minimize        1.0e-6 1.0e-8 500 5000\n"
        )

    with open(os.path.join(out_dir, "LEIA_ME_PASSO_A_PASSO.txt"), "w", encoding="utf-8") as f:
        f.write(
            f"Pacote de Simulacao Pesada — Sator & OmniFp v3.0\n"
            f"Geometria: {st.name} | Nos: {rep['nodes']} | Hastes: {n_struts} | Triangulos STL: {n_tris}\n"
            f"Entropia H(F_{prime}) = {rep['entropy_fp_pct']}% | H({k_classes}) = {rep['entropy_k_pct']}% | Dimeros F_{prime} = {rep['fp_self_bonds']}\n\n"
            "1) CFD (OpenFOAM): abra cfd_openfoam/ no Linux/WSL2 com OpenFOAM instalado.\n"
            "   AVISO: malhas 3D finas podem gerar 2 GB a 20 GB em disco.\n"
            "2) Dinamica Molecular (MACE-MP-0): pip install ase torch mace-torch && python molecular_dynamics/run_mace_relax.py\n"
            "   AVISO: PyTorch + MACE ocupa ~2,5-4,0 GB; trajetorias podem ocupar 500 MB a 5 GB.\n"
            "3) Cota de tokens de IA: 0 tokens (execucao 100% local).\n"
        )

    return {
        "out_dir": out_dir,
        "shape": st.name,
        "nodes": rep["nodes"],
        "struts": n_struts,
        "stl_triangles": n_tris,
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Exporta pacote pronto para CFD (OpenFOAM) e Dinâmica Molecular (MACE/LAMMPS) com aviso de disco/RAM."
    )
    parser.add_argument("--shape", default="fib_cylinder", help="Forma OmniFp (ex.: fib_cylinder, sphere, gyroid, icosa_qc)")
    parser.add_argument("--lattice", default="FCC", help="SC|BCC|FCC")
    parser.add_argument("--radius", type=float, default=3.2, help="Raio característico")
    parser.add_argument("--k", type=int, default=5, help="Número de classes")
    parser.add_argument("--prime", type=int, default=23, help="Corpo primo F_p")
    parser.add_argument("--out-dir", default="heavy_sim_bundle", help="Pasta de saída")
    parser.add_argument("--yes", action="store_true", help="Confirma sem pausa interativa")
    args = parser.parse_args()

    print(WARNING_BANNER)
    if not args.yes:
        ans = input("Deseja gerar o pacote de entrada em '" + args.out_dir + "' agora? [s/N]: ").strip().lower()
        if ans not in ("s", "sim", "y", "yes"):
            print("Operação cancelada pelo usuário.")
            return

    info = generate_bundle(
        out_dir=args.out_dir,
        shape=args.shape,
        lattice=args.lattice,
        radius=args.radius,
        k_classes=args.k,
        prime=args.prime,
    )
    print(
        f"[OK] Pacote gerado em '{info['out_dir']}' | {info['shape']} "
        f"({info['nodes']} nós, {info['struts']} hastes, {info['stl_triangles']} triângulos STL)."
    )


if __name__ == "__main__":
    main()
