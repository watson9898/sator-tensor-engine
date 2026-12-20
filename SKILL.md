---
name: sator-tensor-engine
description: Motor procedural determinístico de 9 órbitas sobre corpos finitos primos F_p (elevação 2D->3D com simetria cristalográfica D_3d e Teorema do Invariante Universal Sigma = s0 + p(p+1)). Use para gerar identidade visual/brasões vetoriais (.SVG), cristais e terrenos 3D (.OBJ/.MTL, .STL, .PLY para Blender/Unity/Godot/Impressão 3D), áudio palindrômico (.WAV), arenas PvP simétricas balanceadas e selos criptográficos anti-fraude para documentos.
---

# Sator Tensor Engine Skill (`sator-tensor-engine`)

Esta skill equipa o agente com um motor matemático determinístico baseado em matrizes bissimétricas de **9 órbitas independentes** sobre qualquer corpo finito primo $\mathbb{F}_p$ (padrão $\mathbb{F}_{23}$ do Quadrado de Sator) e elevação harmônica 3D invariante sob o grupo cristalográfico **$D_{3d}$ (ordem 12)**.

## Quando usar esta skill
- Criar **identidade visual generativa**, brasões, identicons, selos de marca ou padrões vetoriais em **`.SVG`**.
- Gerar **ativos 3D procedurais** (cristais voxel, terrenos contínuos em malha, peças para impressão 3D) em **`.OBJ` + `.MTL`**, **`.STL`** ou **`.PLY`** para Blender, Unity ou Godot.
- Gerar **selos criptográficos anti-fraude** e auditoria de integridade para documentos/contratos/certificados (com prova matemática $\Sigma = s_0 + p(p+1)$).
- Sintetizar **trilhas sonoras palindrômicas** em **`.WAV`** a partir de sementes matemáticas.
- Criar **arenas PvP 100% simétricas** ou grades de amostragem quasi-aleatória de alta entropia ($99{,}98\%$).

## Comandos do Motor CLI (`scripts/sator_engine_pro.py`)

O script principal fica em `scripts/sator_engine_pro.py` dentro da pasta desta skill (sem dependências externas — Python 3 puro).

### 1. Gerar Brasão / Arte Vetorial `.SVG`
```bash
python scripts/sator_engine_pro.py svg --key "NomeDaMarca" --prime 23 --layer 6 --style mosaic --out brand_seal.svg
```
Estilos disponíveis: `mosaic`, `mandala`, `rings`.

### 2. Gerar Cristal 3D `.OBJ` + `.MTL` (Blender / Unity / Godot)
```bash
python scripts/sator_engine_pro.py obj --key "NomeDaMarca" --prime 23 --layer 4 --mode primes --out crystal
```
Modos disponíveis: `primes`, `planes`, `shell`, `all`.

### 3. Gerar Terreno 3D Contínuo `.OBJ` (Compressão ~12.982:1)
```bash
python scripts/sator_engine_pro.py terrain --key "NomeDaMarca" --prime 23 --layer 23 --out terrain_47x47.obj
```

### 4. Gerar Peça 3D `.STL` (Impressão 3D)
```bash
python scripts/sator_engine_pro.py stl --key "NomeDaMarca" --prime 23 --layer 4 --mode primes --out sculpture.stl
```

### 5. Sintetizar Trilha Musical Palindrômica `.WAV`
```bash
python scripts/sator_engine_pro.py wav --key "NomeDaMarca" --prime 23 --out melody.wav
```

### 6. Assinar / Auditar Documento (Selo Anti-Fraude)
```bash
python scripts/sator_engine_pro.py sign --text "Texto do contrato ou certificado" --prime 23
```

## Propriedades Matemáticas Garantidas
- **9 Sementes Mínimas:** $1 + 4 \times 2 + 4 \times 4 = 25$ células $5 \times 5$ sob bissimetria $D_2$.
- **Elevação Harmônica 3D:** $C(x,y,z) = \phi_p(M(x,y) + M(x,z) + M(y,z) - T(x) - T(y) - T(z) + s_0)$.
- **Teorema do Invariante Universal ($m = p$):** $\Sigma_{\text{ciclo}} = s_0 + p(p+1)$ simultaneamente nos 13 eixos centrais 3D (ex: $565$ em $\mathbb{F}_{23}$ com $s_0 = 13$).
