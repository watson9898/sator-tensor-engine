# Tutorial Completo: Simulações Pesadas de CFD (OpenFOAM / Navier–Stokes) e Dinâmica Molecular (LAMMPS / MACE-MP-0)

Este guia mostra passo a passo como usar o **Sator & OmniF$_p$ Tensor Engine (v3.0)** para preparar e rodar simulações avançadas de **escoamento de fluidos (CFD)** e **estabilidade atômica (Dinâmica Molecular / Potenciais Neurais)** nas peças geradas pelo motor.

---

## ⚠️ Aviso Importante Antes de Começar (Disco, RAM e Cota de Tokens)

| Recurso | CFD (OpenFOAM / ANSYS) | Dinâmica Molecular (MACE / LAMMPS) |
| :--- | :--- | :--- |
| **Cota de Tokens de IA** | **0 tokens** (roda 100% offline no seu PC) | **0 tokens** (roda 100% offline no seu PC) |
| **Dependências Externas** | OpenFOAM (~1,5 GB) ou ANSYS | PyTorch + ASE + MACE (~2,5–4,0 GB) ou LAMMPS |
| **Espaço em Disco Gerado** | **2 GB a 20 GB** por simulação (malha 3D + campos de velocidade/pressão) | **500 MB a 5 GB** por trajetória atômica |
| **Memória RAM Recomendada** | 16 GB+ (mínimo 8 GB para malha grossa) | 8–16 GB (GPU NVIDIA acelera 20×–50×) |

> **Por que isso fica separado do motor principal?**  
> O motor `sator-tensor-engine` roda leve em segundos usando apenas `numpy`. Já simulações de CFD e Dinâmica Molecular exigem gigabytes de bibliotecas externas e geram gigabytes de arquivos temporários. Por isso, entregamos um **gerador de pacote pronto** (`export_heavy_sim_bundle.py` / `EXECUTAR_SIMULACAO_PESADA_CFD_MD.bat`) que exporta todos os arquivos de entrada sem pesar o repositório.

---

## Passo 1: Gerar o Pacote Pronto (1 Clique ou 1 Comando)

### Opção A — Clique duplo no Windows (Executável `.bat`)
Dê clique duplo em [`EXECUTAR_SIMULACAO_PESADA_CFD_MD.bat`](../EXECUTAR_SIMULACAO_PESADA_CFD_MD.bat) na raiz do projeto. Ele exibirá o aviso de espaço em disco, pedirá sua confirmação e criará a pasta `heavy_sim_bundle/` com tudo pronto.

### Opção B — Via linha de comando (Windows / Linux / macOS)
```bash
python scripts/export_heavy_sim_bundle.py --shape fib_cylinder --out-dir heavy_sim_bundle --yes
```

O comando cria automaticamente:
```text
heavy_sim_bundle/
├── cfd_openfoam/
│   ├── constant/triSurface/omni_part.stl   # Peça 3D estanque gerada pelo OmniF_p
│   ├── system/controlDict                  # Controle do solver simpleFoam (Navier-Stokes)
│   ├── 0/U  e  0/p                         # Condições de contorno (entrada/saída de fluido)
│   └── rodar_openfoam.sh                   # Script pronto para OpenFOAM (Linux/WSL2)
├── molecular_dynamics/
│   ├── omni_structure.xyz                  # Estrutura atômica Extended XYZ (OVITO/ASE/MACE)
│   ├── POSCAR                              # Estrutura VASP POSCAR
│   ├── in.lammps_omni                      # Deck de entrada pronto para LAMMPS
│   └── run_mace_relax.py                   # Script Python pronto para relaxação MACE-MP-0
└── LEIA_ME_PASSO_A_PASSO.txt
```

---

## Passo 2: Rodar CFD (Escoamento de Fluidos — OpenFOAM)

1. Instale o **OpenFOAM** (no Windows, via WSL2 Ubuntu: `sudo apt install openfoam` ou imagem oficial [openfoam.org](https://openfoam.org)).
2. Entre na pasta gerada `heavy_sim_bundle/cfd_openfoam/` e execute:
   ```bash
   bash rodar_openfoam.sh
   ```
3. Abra os resultados no **ParaView** (`paraFoam`) para visualizar linhas de corrente, queda de pressão ($\Delta P$) e permeabilidade de Darcy $k_D = \frac{\mu L Q}{A \Delta P}$.

---

## Passo 3: Rodar Dinâmica Molecular / Relaxação Atômica (MACE-MP-0 ou LAMMPS)

### Opção 3A — MACE-MP-0 (Potencial Neural Quântico via Python/ASE)
```bash
pip install ase torch mace-torch
python heavy_sim_bundle/molecular_dynamics/run_mace_relax.py
```
O script calcula a **energia potencial total (eV/átomo)** e as forças atômicas da estrutura determinística gerada pelo OmniF$_p$ (comparável diretamente contra um controle aleatório de mesma composição).

### Opção 3B — LAMMPS (Simulação Clássica / EAM / MEAM)
```bash
lmp -in heavy_sim_bundle/molecular_dynamics/in.lammps_omni
```

---

## Passo 4 (Opcional): Gerar um Executável `.exe` Standalone para Distribuir

Se quiser empacotar o gerador de simulações pesadas em um único `.exe` para rodar em PCs Windows sem Python instalado:

```bash
pip install pyinstaller
pyinstaller --onefile --name OmniFp_SimBundle scripts/export_heavy_sim_bundle.py
```
O executável final será gerado em `dist/OmniFp_SimBundle.exe` (roda 100% offline, **0 tokens de IA**).
