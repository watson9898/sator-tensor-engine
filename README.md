# Sator Tensor Engine (`sator-tensor-engine`)

Motor procedural determinístico de **9 órbitas** sobre corpos finitos primos $\mathbb{F}_p$ com elevação harmônica 3D invariante sob o grupo cristalográfico **$D_{3d}$ (ordem 12)** e prova do **Teorema do Invariante Universal** ($\Sigma_{\text{ciclo}} = s_0 + p(p+1)$).

## O que está incluído neste repositório
- **`SKILL.md` + `scripts/sator_engine_pro.py`** — Skill universal para agentes de IA (Antigravity, Claude Code, Codex, Cursor, Gemini CLI, Cline) com CLI zero-dependências.
- **`studio/index.html`** — **Sator Studio Pro**: suíte web interativa para identidade visual vetorial (`.SVG`, 4K `.PNG`), geração procedural 3D (`.OBJ`, `.STL`, `.PLY`, Heightmap) e fábrica em lote (16× Contact Sheet).
- **`blender_sator_addon.py`** — Add-on nativo para Blender 3.6+ / 4.x (*Add → Mesh → Sator Tensor Crystal*).
- **`ZENODO_PAPER.md`** — Manuscrito científico pronto para submissão no Zenodo (DOI).

## Uso Rápido (CLI)
```bash
# 1. Brasão vetorial .SVG a partir de uma marca/chave
python scripts/sator_engine_pro.py svg --key "MinhaMarca" --prime 23 --layer 6 --style mosaic --out brand.svg

# 2. Cristal 3D .OBJ + .MTL para Blender / Unity / Godot
python scripts/sator_engine_pro.py obj --key "MinhaMarca" --prime 23 --layer 4 --mode primes --out crystal.obj

# 3. Terreno 3D contínuo .OBJ (compressão 12.982:1)
python scripts/sator_engine_pro.py terrain --key "MinhaMarca" --prime 23 --layer 23 --out terrain.obj

# 4. Peça 3D .STL para impressão 3D
python scripts/sator_engine_pro.py stl --key "MinhaMarca" --prime 23 --layer 4 --out print3d.stl

# 5. Trilha musical palindrômica .WAV
python scripts/sator_engine_pro.py wav --key "MinhaMarca" --prime 23 --out melody.wav

# 6. Selo criptográfico anti-fraude
python scripts/sator_engine_pro.py sign --text "Contrato #2026" --prime 23
```

## Licença
CC-BY-4.0 / MIT — Livre para uso comercial, criativo e científico.
