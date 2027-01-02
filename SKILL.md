---
name: sator-tensor-engine
description: Motor algébrico determinístico v3.1 sobre corpos finitos primos arbitrários F_p (sem teto numérico — validado até F_1.000.003 via redução de reticulados LLL). Combina tensores bissimétricos D_3d, campos híbridos Korobov-Galois / Constante Plástica rho_3, Quasicristal Icosaédrico 3D (6D->3D via phi), TPMS Gyroid modulado por Phi_p, estruturas comprimidas Fibonacci+Pi, adaptador universal de qualquer malha .STL/.OBJ (--shape mesh), análise espectral/fonônica (Fiedler lambda_2 + K phi = omega^2 M phi), validação em vigas Timoshenko 3D (CalculiX 2.22), CFD em meios porosos 3D (TRT-LBM D3Q19), relaxação atomística & MD 300 K (ASE/EMT HEA), showcase fotorrealista Blender 5.2 e provas formais paramétricas em Lean 4.
---

# Sator & OmniF$_p$ Tensor Engine Skill (`sator-tensor-engine` v3.1)

Motor matemático 100% determinístico sobre **qualquer corpo finito primo $\mathbb{F}_p$** ($p \ge 5$, sem limite fixo em 23):
- **Núcleo v1.0 ($D_2 \to D_{3d}$):** 9 órbitas independentes + elevação harmônica 3D + Teorema do Invariante Universal $\Sigma_{\text{ciclo}} = s_0 + p(p+1)$.
- **Arquitetura Universal v2.2–v3.0 (`OmniF_p`):** busca híbrida Korobov $(1,g,g^2)$ + Constante Plástica $\rho_3$ + LLL até $\mathbb{F}_{1.000.003}$, redes reais **SC/BCC/FCC**, **Quasicristal Icosaédrico 6D→3D** (`icosa_qc`), **TPMS Gyroid** (`gyroid`), formas **SDF** com poda $k$-core, cascas conformais Fibonacci+$\pi$, adaptador universal `.STL`/`.OBJ` (`--shape mesh`), cota exata ($\ge 99\%$ entropia) e 2-Opt incremental $O(1)$.
- **Validação Multifísica v3.1:**
  - `scripts/fea_truss_benchmark.py` (`omni-fea`): rigidez direta $Ku=f$ + Fiedler $\lambda_2$ + espectro fonônico.
  - `scripts/calculix_timoshenko_audit.py` (`omni-ccx`): vigas Timoshenko 3D B31 (CalculiX 2.22, `-15,68%` von Mises no `fib_cylinder`).
  - `scripts/cfd_lbm_porous_audit.py`: CFD em meios porosos 3D (TRT-LBM D3Q19 $\Lambda=3/16$: `icosa_qc` maior permeabilidade $k_D S_v^2 = 0{,}5048$, `gyroid` menor estagnação $1{,}4\%$).
  - `scripts/atomistic_ase_emt_audit.py`: física atômica bulk PBC em liga HEA FCC `Cu-Ni-Pd-Pt-Ag` (ASE/EMT, alívio de distorção RMSD `-38%` e supressão de pares Ag–Ag em ~81%).
  - `scripts/blender_render_showcase.py`: renders PBR 4K e vídeo turntable 360° em Blender 5.2.3.
- **Verificação Formal em Lean 4 (3 módulos · 0 `sorry`):** `lean/SatorF23.lean`, `lean/OmniF23Proofs.lean` e `lean/OmniFpGeneral.lean`.

## Comandos CLI (`pip install -e ".[dev]"` ou via `python scripts/...`)

```bash
# 1. Auditoria universal (8 formas), escala até F_1009 e FEA 3D
omni-fp audit
omni-fp scale
omni-fea --trials 12

# 2. Gerar metamaterial sólido .STL imprimível em 3D (com base plana opcional)
omni-fp stl --shape fib_sphere --k 5 --radius 3.8 --base-plate --out fib_sphere.stl
omni-fp stl --shape torus --lattice SC --k 6 --radius 4.2 --base-plate --out torus_sc.stl

# 3. Exportar estrutura atômica .XYZ ou VASP POSCAR
omni-fp xyz --shape cylinder --lattice BCC --k 5 --out cyl_bcc.xyz
omni-fp poscar --shape hollow_dome --lattice FCC --k 5 --out POSCAR_dome

# 4. Motor Clássico D_3d (zero dependências)
sator-engine svg --key "NomeDaMarca" --prime 23 --layer 6 --style mosaic --out brand_seal.svg
sator-engine obj --key "NomeDaMarca" --prime 23 --layer 4 --mode primes --out crystal
sator-engine sign --text "Texto do contrato" --prime 1009
```
Formas suportadas: `cube`, `sphere`, `ellipsoid`, `cylinder`, `torus`, `hollow_dome`, `cone`, `gyroid`, `icosa_qc`, `diffeo_sphere`, `fib_sphere`, `plastic_sphere`, `fib_cylinder`, `fib_ellipsoid`, `fib_torus`, `mesh` (`--mesh-file arquivo.stl|.obj`).  
Redes suportadas: `SC` ($Z=6$), `BCC` ($Z=8$), `FCC` ($Z=12$).
