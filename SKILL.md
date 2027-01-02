---
name: sator-tensor-engine
description: Motor algébrico determinístico v2.2 sobre corpos finitos primos arbitrários F_p (sem teto numérico, validado até p=1009+). Combina tensores bissimétricos D_3d de 9 órbitas, campos híbridos Korobov-Galois / Constante Plástica rho_3 (OmniF_p), estruturas comprimidas Fibonacci+Pi/Plastic-rho3 (fib_sphere, plastic_sphere, fib_cylinder, fib_ellipsoid, fib_torus equal-area), adaptador universal de qualquer malha .STL/.OBJ (--shape mesh), poda topológica k-core, provas formais paramétricas em Lean 4 e validação mecânica FEA 3D (Ku=f). Use para gerar metamateriais .STL sólidos imprimíveis em 3D (com --base-plate), estruturas .XYZ/POSCAR, benchmarks FEA, identidade visual .SVG, ativos .OBJ/.MTL, áudio .WAV e selos auditáveis.
---

# Sator & OmniF$_p$ Tensor Engine Skill (`sator-tensor-engine` v2.2)

Motor matemático 100% determinístico sobre **qualquer corpo finito primo $\mathbb{F}_p$** ($p \ge 5$, sem limite fixo em 23):
- **Núcleo v1.0 ($D_2 \to D_{3d}$):** 9 órbitas independentes + elevação harmônica 3D + Teorema do Invariante Universal $\Sigma_{\text{ciclo}} = s_0 + p(p+1)$.
- **Arquitetura Universal v2.1 (`OmniF_p`):** busca híbrida Korobov $(1,g,g^2)$ + Constante Plástica $\rho_3$, redes reais **SC/BCC/FCC**, formas **SDF** com poda $k$-core de nós soltos, **cascas conformais Fibonacci+$\pi$** (`fib_sphere`, `fib_torus`), difeomorfismo Cube-to-Sphere, cota exata ($\ge 99\%$ entropia) e 2-Opt incremental $O(1)$.
- **Validação Física FEA 3D:** `scripts/fea_truss_benchmark.py` (`omni-fea`) resolve $Ku = f$ em massa idêntica (redução de até `11,8%` no pico de tensão axial).
- **Verificação Formal em Lean 4 (3 módulos · 0 `sorry`):** `lean/SatorF23.lean`, `lean/OmniF23Proofs.lean` e `lean/OmniFpGeneral.lean` (paramétrico para todo $p$).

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
Formas suportadas: `cube`, `sphere`, `ellipsoid`, `cylinder`, `torus`, `hollow_dome`, `cone`, `diffeo_sphere`, `fib_sphere`, `plastic_sphere`, `fib_cylinder`, `fib_ellipsoid`, `fib_torus`, `mesh` (`--mesh-file arquivo.stl|.obj`).  
Redes suportadas: `SC` ($Z=6$), `BCC` ($Z=8$), `FCC` ($Z=12$).
