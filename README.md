# Sator & OmniF$_p$ Tensor Engine (`sator-tensor-engine` v2.1)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25776986.svg)](https://doi.org/10.5281/zenodo.25776986)
[![CI — Python Tests & Lean 4](https://github.com/watson9898/sator-tensor-engine/actions/workflows/ci.yml/badge.svg)](https://github.com/watson9898/sator-tensor-engine/actions/workflows/ci.yml)

> **Arquitetura algébrica determinística sobre corpos finitos primos arbitrários $\mathbb{F}_p$ — combinando tensores bissimétricos $D_{3d}$ de 9 órbitas, campos universais Korobov–Galois / Constante Plástica $\rho_3$ (OmniF$_p$) para qualquer geometria 3D com $\ge 99\%$ de entropia, provas formais paramétricas em Lean 4 e validação física via Elementos Finitos 3D (FEA).**  
> *Pacote instalável (`pip install -e .`) + Skill multi-IA + Studio Web v2.1 + Blender Add-on v2.0 + GitHub Actions CI (Lean 4 + `pytest`).*

![Da Epigrafia Romana ao Tensor Cristalográfico 3D](docs/images/origin_tensor.jpg)

---

## Novidades da Versão 2.1 (Provas Paramétricas Lean 4 + FEA 3D + Cascas Fibonacci+$\pi$)

1. **Verificação Formal Completa em Lean 4 (`lean/`, 3 módulos · 0 erros · 0 `sorry`):**
   - [`lean/OmniFpGeneral.lean`](lean/OmniFpGeneral.lean): provas **paramétricas para qualquer primo $p$** — Obstrução de Paridade geral (`general_parity_obstruction`), uniformidade exata de $\Phi_p$ em $p^3$ (`phiP_exists_w`, `phiP_unique_w`), não-colisão cristalina geral (`phiIntP_shift_ne`) e prova por indução do Invariante Universal $\Sigma_{\text{ciclo}} = s_0 + p(p+1)$ (verificado até $\mathbb{F}_{1009}$).
   - [`lean/OmniF23Proofs.lean`](lean/OmniF23Proofs.lean): instância de referência $\mathbb{F}_{23}$ — zero dímeros simultâneo em SC/BCC/FCC, bola de 92 vizinhos livres ($d_{\min} = 3a$, $94{,}0\%$ Hermite) e 6 classes sem autoligações.
   - [`lean/SatorF23.lean`](lean/SatorF23.lean): simetria cristalográfica $D_{3d}$, fidelidade dos 3 planos centrais e obstrução de paridade em $C_n$.
2. **Validação Física Mecânica via FEA 3D (`scripts/fea_truss_benchmark.py`):**
   - Solucionador linear-elástico de rigidez direta ($Ku = f$, resíduo $< 4 \times 10^{-9}$) comparando treliças OmniF$_p$ contra 12 controles aleatórios de **mesma massa exata**: redução de até **$11{,}78\%$ no pico de tensão axial** e ganho de **$+1{,}0\%$ a $+1{,}7\%$ na rigidez específica** com isotropia triaxial de até `0.998`.
3. **Motor Universal OmniF$_p$ v2.1 (`scripts/omni_f23_engine.py`):**
   - **Busca híbrida Korobov $(1,g,g^2)$ + Constante Plástica $\rho_3$** ($x^3 = x + 1$) alcançando $92{,}7\%$ do limite de Hermite em $\mathbb{F}_{233}$ e $89{,}3\%$ em $\mathbb{F}_{1009}$ (4.168 vizinhos livres).
   - **Poda topológica ($k$-core)** removendo nós soltos de borda + **cascas conformais Fibonacci+$\pi$** (`fib_sphere`, `fib_torus`) eliminando o efeito *staircasing* em peças curvas.
   - **2-Opt incremental $O(1)$ por candidato**, exportação **`.STL` sólido com opção `--base-plate`** (base plana de aderência para impressão 3D), `.OBJ`, `.XYZ` e `POSCAR`.
4. **Empacotamento & CI (`pyproject.toml` + `.github/workflows/ci.yml`):**
   - Instalação com `pip install -e ".[dev]"` expondo os comandos nativos `sator-engine`, `omni-fp` e `omni-fea`, mais pipeline de CI validando `pytest` e os 3 módulos Lean 4 automaticamente.

---

## Auditoria Universal & Validação Física FEA 3D

### 1. Entropia & Anti-Aglomeração em 8 Formas (`omni-fp audit`)
| Forma / Rede | Nós ($N$) | Grau Mín. | $H(\mathbb{F}_{23})$ | $H(k)$ | Anti-Aglomeração | $\bar{\alpha}_{ii}$ | Dímeros $\mathbb{F}_{23}$ | Dímeros $k$ vs. Rand |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Esfera (FCC, $k=5$)** | 1.253 | `6` | `99.999%` | `100.000%` | `79.51%` | `+0.795` | **`0`** | `269` vs `1310.0` |
| **Esfera Conformal Fib+$\pi$ ($k=5$)** | 609 | `8` | `99.994%` | `100.000%` | **`90.41%`** | **`+0.904`** | **`0`** | `51` vs `527.4` |
| **Cilindro (BCC, $k=5$)** | 515 | `3` | `99.992%` | `100.000%` | `98.81%` | `+0.988` | **`0`** | `4` vs `332.3` |
| **Toro (SC, $k=6$)** | 248 | `2` | `99.976%` | `99.996%` | **`100.00%`** | **`+1.000`** | **`0`** | **`0`** vs `92.8` |
| **Toro Conformal Fib+$\pi$ ($k=6$)** | 180 | `6` | `99.962%` | `100.000%` | **`100.00%`** | **`+1.000`** | **`0`** | **`0`** vs `93.5` |
| **Domo Oco (FCC, $k=5$)** | 890 | `3` | `99.998%` | `100.000%` | `89.34%` | `+0.894` | **`0`** | `87` vs `813.5` |
| **Cone (BCC, $k=5$)** | 286 | `2` | `99.975%` | `99.999%` | `98.27%` | `+0.983` | **`0`** | `3` vs `167.8` |
| **Esfera Difeomórfica ($9^3$, $k=6$)** | 729 | `3` | `99.997%` | `99.999%` | **`100.00%`** | **`+1.000`** | **`0`** | **`0`** vs `324.2` |

### 2. Benchmark Físico FEA 3D em Massa Idêntica (`omni-fea --trials 12`)
| Geometria | Nós / Hastes | $K/M$ Omni vs. Rand | $\Delta K$ vs. Rand | Redução $\sigma_{\max}$ | Isotropia Triaxial | Resíduo $\|Ku-f\|/\|f\|$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Esfera FCC** | 369 / 1.812 | `5.008` vs `4.951` | **`+1.14%`** | **`+11.78%`** | `0.9720` | `3.7e-9` |
| **Esfera Fib+$\pi$** | 330 / 1.475 | `3.235` vs `3.180` | **`+1.72%`** | **`+4.56%`** | `0.9456` | `3.7e-9` |
| **Cilindro FCC** | 489 / 2.372 | `5.868` vs `5.809` | **`+1.01%`** | **`+0.62%`** | `0.9388` | `3.3e-9` |
| **Cubo FCC** | 365 / 1.728 | `10.250` vs `10.081` | **`+1.67%`** | **`+4.86%`** | `0.9981` | `2.4e-9` |

### 3. Generalização Híbrida Korobov + Plastic $\rho_3$ (Sem Teto no 23)
| Corpo Primo $\mathbb{F}_p$ | Vetor $(1, a_1, a_2)$ | $d_{\min}$ | Vizinhos Livres | % Teto Hermite | $\Sigma_{\text{ciclo}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **$\mathbb{F}_{23}$** | `(1, 3, 9)` *(Korobov)* | `3.00a` | `92` | `94.0%` | `565` |
| **$\mathbb{F}_{89}$** | `(1, 5, 25)` *(Korobov)* | `4.36a` | `340` | `87.0%` | `8.023` |
| **$\mathbb{F}_{233}$** | `(1, 176, 133)` *(Plastic $\rho_3$)* | `6.40a` | `1.044` | **`92.7%`** | `54.535` |
| **$\mathbb{F}_{503}$** | `(1, 15, 225)` *(Korobov)* | `8.12a` | `2.204` | `91.0%` | `253.525` |
| **$\mathbb{F}_{1009}$** | `(1, 10, 100)` *(Korobov)* | `10.05a` | `4.168` | `89.3%` | `1.019.103` |

---

## O Que o Motor Faz na Prática

### 1. Metamateriais 3D & Impressão 3D (FDM / SLA / SLM)
Gera peças sólidas `.STL` estanques com hastes graduadas e base opcional (`--base-plate`) em **esferas, esferas conformais Fibonacci+$\pi$, cilindros, toros, domos ocos, cones ou cubos**, além de luminárias, medalhões e vasos paramétricos $D_{3d}$.

![Luminária Paramétrica Impressa em 3D](docs/images/print3d_lamp.jpg)
![Medalhão Arquitetônico em Baixo-Relevo na Mesa PEI](docs/images/print3d_medallion.jpg)
![Vaso Paramétrico e Escultura Cristalina Impressos em 3D](docs/images/print3d_vase_sculpture.jpg)

### 2. Geração Procedural 3D ($D_{3d}$ & OmniF$_p$) + Blender / Unity / Godot
![Geração Procedural 3D com Simetria D3d](docs/images/procedural_3d.jpg)

### 3. Identidade Visual Generativa, Selos Auditáveis & Ciência de Dados
![Identidade Visual Generativa e Selos Criptográficos](docs/images/visual_identity.jpg)
![Transição Dimensional 2D para 3D e Entropia de Shannon](docs/images/math_entropy.jpg)

---

## Instalação & Uso Rápido via CLI

```bash
# Instalar pacote Python e comandos globais (sator-engine, omni-fp, omni-fea)
pip install -e ".[dev]"

# 1. Auditoria universal, escala até F_1009 e benchmark físico FEA 3D
omni-fp audit
omni-fp scale
omni-fea --trials 12

# 2. Gerar treliça metamaterial .STL sólida imprimível em 3D (com base plana de aderência)
omni-fp stl --shape fib_sphere --k 5 --radius 3.8 --base-plate --out fib_sphere.stl
omni-fp stl --shape torus --lattice SC --k 6 --radius 4.2 --base-plate --out torus_sc.stl

# 3. Exportar estrutura atômica .XYZ (OVITO / ASE / VESTA / MACE) ou VASP POSCAR
omni-fp xyz --shape cylinder --lattice BCC --k 5 --out cyl_bcc.xyz
omni-fp poscar --shape hollow_dome --lattice FCC --k 5 --out POSCAR_dome

# 4. Comandos clássicos D_3d (zero dependências)
sator-engine svg --key "MinhaMarca" --prime 23 --layer 6 --style mosaic --out brand.svg
sator-engine sign --text "Contrato #2026" --prime 1009
```

---

## Verificação Formal (Lean 4) & Testes Automatizados (`pytest`)

```bash
# Validar todos os 3 módulos formais no kernel do Lean 4 (sem Mathlib)
lean lean/SatorF23.lean
lean lean/OmniF23Proofs.lean
lean lean/OmniFpGeneral.lean

# Rodar suíte completa de testes automatizados (27 testes)
pytest -v
```

---

## Instalação da Skill em Todas as IAs

```powershell
# Windows (PowerShell)
.\install.ps1
```
```bash
# macOS / Linux
chmod +x install.sh && ./install.sh
```

---

## Estrutura do Repositório

```text
sator-tensor-engine/
├── .github/workflows/ci.yml      # CI automático: pytest + FEA smoke + Lean 4 (3 módulos)
├── pyproject.toml                # Empacotamento PEP 621 (CLIs: sator-engine, omni-fp, omni-fea)
├── lean/
│   ├── SatorF23.lean             # Provas Lean 4: C_n (D_3d), Obstrução de Paridade, C*_23
│   ├── OmniF23Proofs.lean        # Provas Lean 4: Korobov-Galois Φ_23, SC/BCC/FCC, bola 92 viz.
│   └── OmniFpGeneral.lean        # Provas Paramétricas Lean 4 para QUALQUER primo p
├── scripts/
│   ├── omni_f23_engine.py        # Motor Universal OmniF_p v2.1 (SDF, Fib+π, poda, 2-Opt O(1), .STL)
│   ├── fea_truss_benchmark.py    # Benchmark físico FEA 3D (rigidez direta Ku=f, iso-massa)
│   └── sator_engine_pro.py       # Motor CLI unificado (v1.0 zero-deps + subcomando omni)
├── tests/
│   └── test_sator_and_omni.py    # Suíte pytest (27 testes: teoremas, formas, FEA, N>1000, p=1009)
├── studio/index.html             # Studio Pro v2.1 (OmniF_p 3D Lab + Fib+π + Brand + Lean 4)
├── blender_sator_addon.py        # Add-on Blender v2.0 (Sator Crystal D_3d + OmniF_p Metamaterial)
├── ZENODO_PAPER.md               # Artigo científico v2.1 (Lean 4 paramétrico + FEA 3D)
├── zenodo_metadata.json          # Metadados Zenodo v2.1.0
├── SKILL.md                      # Manifesto da Skill v2.1
└── install.sh / install.ps1      # Instaladores multi-IA
```

---

## Licença & Citação

Distribuído sob licença **CC-BY 4.0** / Código aberto. Consulte [`ZENODO_PAPER.md`](ZENODO_PAPER.md) e [`zenodo_metadata.json`](zenodo_metadata.json) para citação acadêmica da versão **2.1.0**.
