# Sator Tensor Engine (`sator-tensor-engine`)

> **Motor procedural determinístico de 9 órbitas sobre corpos finitos primos $\mathbb{F}_p$ com simetria cristalográfica $D_{3d}$ (ordem 12) e prova matemática do Invariante Universal.**  
> *Skill instalável para Antigravity, Claude Code, Codex, Cursor, Gemini CLI e Cline + Studio Web 2D/3D + Add-on nativo para Blender.*

![Da Epigrafia Romana ao Tensor Cristalográfico 3D](docs/images/origin_tensor.jpg)

---

## O Problema que Esta Ferramenta Resolve

Geradores procedurais tradicionais (como *Perlin Noise* ou ruído aleatório) produzem caos orgânico sem proporção global, exigindo modelagem manual pesada quando se precisa de **simetria arquitetônica exata**, **identidade visual reproduzível** ou **auditoria matemática**.

O **Sator Tensor Engine** resolve isso reduzindo qualquer estrutura 2D ou 3D simétrica a apenas **9 sementes numéricas** (9 bytes), gerando deterministicamente:
- **Identidade Visual & Brasões Vetoriais (`.SVG` / 4K `.PNG`)** com proporção exata em todas as direções.
- **Ativos 3D Prontos para Produção (`.OBJ` + `.MTL`, `.STL` para impressão 3D, `.PLY` e Terrenos Contínuos)** com compressão real superior a **10.000:1**.
- **Selos Criptográficos Anti-Fraude** para documentos e certificados (qualquer alteração de 1 dígito invalida o selo e altera a assinatura).
- **Trilhas Musicais Palindrômicas (`.WAV`)** e **Arenas PvP 100% Balanceadas**.

---

## O Que Ele É Capaz de Fazer (Na Prática)

### 1. Geração Procedural 3D para Blender, Unity, Godot e Impressão 3D
Gera cristais, esculturas arquitetônicas, relevos sólidos imprimíveis em `.STL` e terrenos contínuos `.OBJ` com **simetria cristalográfica $D_{3d}$ (100% exata nas 6 direções)** a partir de apenas 9 sementes.

![Geração Procedural 3D com Simetria D3d](docs/images/procedural_3d.jpg)

### 2. Identidade Visual Generativa, Brasões Vetoriais & Selos Anti-Fraude
Converte qualquer nome de marca, projeto ou texto de contrato em um padrão geométrico único (`.SVG` escalável) acompanhado de um **invariante matemático auditável** ($\Sigma_{\text{ciclo}} = s_0 + p(p+1)$).

![Identidade Visual Generativa e Selos Criptográficos](docs/images/visual_identity.jpg)

### 3. Ciência de Dados, Entropia & Transição Dimensional (2D → 3D)
Atinge **99,98% da entropia máxima de Shannon** preservando simetria espacial rígida — ideal para grades de amostragem balanceadas, simulações discretas e estudo de corpos finitos primos $\mathbb{F}_p$.

![Transição Dimensional 2D para 3D e Entropia de Shannon](docs/images/math_entropy.jpg)

---

## Aplicações Reais na Impressão 3D (FDM & Resina SLA)

Um dos maiores diferenciais do **Sator Tensor Engine** na fabricação aditiva é gerar peças **100% proporcionais e harmônicas em todas as direções** a partir de apenas **9 sementes** — eliminando horas de modelagem manual no CAD/Blender e permitindo criar séries personalizadas exclusivas (cada nome de cliente gera uma geometria única e irrepetível).

### 1. Luminárias & Abajures Paramétricos (Projeção de Sombras Simétricas)
A malha modular bissimétrica cria aberturas geométricas perfeitamente distribuídas: quando iluminada por dentro com LED quente, projeta padrões simétricos de luz e sombra sobre mesas e paredes.

![Luminária Paramétrica Impressa em 3D](docs/images/print3d_lamp.jpg)

### 2. Medalhões, Quadros em Baixo-Relevo & Troféus (Zero Suportes)
Relevos arquitetônicos escalonados com base sólida contínua são **100% imprimíveis sem suportes** em qualquer impressora FDM (Bambu Lab, Prusa, Ender) usando filamento Silk Gold, PLA Matte ou troca de cor por camada (*filament swap*).

![Medalhão Arquitetônico em Baixo-Relevo na Mesa PEI](docs/images/print3d_medallion.jpg)

### 3. Vasos Paramétricos, Esculturas de Mesa & Peças de Decoração
Projetando o campo de alturas harmônicas sobre superfícies curvas ou volumes $D_{3d}$, o motor gera vasos facetados, totens, cristais decorativos, peças de jogos de tabuleiro e chaveiros geométricos sob demanda.

![Vaso Paramétrico e Escultura Cristalina Impressos em 3D](docs/images/print3d_vase_sculpture.jpg)

#### Recomendações Rápidas para Fatiador (OrcaSlicer / PrusaSlicer / Cura)
- **Altura de camada:** `0.16 mm` a `0.20 mm` (FDM) ou `0.05 mm` (Resina SLA para microdetalhes).
- **Suportes:** **Desligados** para medalhões/relevos com base sólida; ativar suporte tipo árvore apenas para cristais vazados em $D_{3d}$.
- **Preenchimento (Infill):** `15% Gyroid` (resistência leve) ou `Vase Mode` para luminárias e vasos.
- **Gerar `.STL` direto pelo CLI:**
  ```bash
  python scripts/sator_engine_pro.py stl --key "NomeDoCliente" --prime 23 --layer 4 --mode primes --out peca_3d.stl
  ```

---

## Como Foi Descoberto (Fundamento Científico)

A arquitetura nasceu da análise algébrica do **Quadrado de Sator** (*SATOR–AREPO–TENET–OPERA–ROTAS*, século I d.C.) codificado no alfabeto latino clássico de **23 letras** — que, por ser um número primo, define naturalmente o corpo finito $\mathbb{F}_{23}$.

1. **Redução para 9 Sementes (Órbitas $D_2$):** Sob bissimetria, as 25 posições de uma matriz $5 \times 5$ colapsam em exatamente **9 órbitas independentes** ($1 + 4\times 2 + 4\times 4 = 25$).
2. **Expansão Modular & Elevação Harmônica 3D:** Aplicando diferenças finitas módulo $p$ e a elevação harmônica $C(x,y,z) = \phi_p(M(x,y) + M(x,z) + M(y,z) - T(x) - T(y) - T(z) + s_0)$, a simetria sobe do plano ($D_2$, ordem 4) para o grupo cristalográfico tridimensional **$D_{3d}$ (ordem 12)**.
3. **Teorema do Invariante Universal em $\mathbb{F}_p$:** A generalização para qualquer corpo primo $\mathbb{F}_p$ demonstrou que, na camada de ciclo completo $m = p$, todos os 13 eixos centrais 3D convergem simultaneamente para a mesma soma exata:

$$\Sigma_{\text{ciclo}}(m = p) = s_0 + p(p + 1)$$

*(Em $\mathbb{F}_{23}$ com $s_0 = 13$, todos os 13 eixos somam exatamente **565**.)*

---

## Instalação Rápida em Todas as IAs (1 Comando)

Clone o repositório e execute o instalador para ativar a skill automaticamente no **Antigravity, Claude Code, Codex, Cursor, Gemini CLI e Cline**:

### Windows (PowerShell)
```powershell
git clone https://github.com/watson9898/sator-tensor-engine.git
cd sator-tensor-engine
.\install.ps1
```

### macOS / Linux
```bash
git clone https://github.com/watson9898/sator-tensor-engine.git
cd sator-tensor-engine
chmod +x install.sh && ./install.sh
```

---

## Uso Direto via CLI (Zero Dependências — Python 3)

```bash
# 1. Brasão vetorial .SVG a partir de uma marca/chave
python scripts/sator_engine_pro.py svg --key "MinhaMarca" --prime 23 --layer 6 --style mosaic --out brand.svg

# 2. Cristal 3D .OBJ + .MTL para Blender / Unity / Godot
python scripts/sator_engine_pro.py obj --key "MinhaMarca" --prime 23 --layer 4 --mode primes --out crystal.obj

# 3. Terreno 3D contínuo .OBJ (compressão > 12.000:1)
python scripts/sator_engine_pro.py terrain --key "MinhaMarca" --prime 23 --layer 23 --out terrain.obj

# 4. Peça 3D .STL pronta para impressão 3D
python scripts/sator_engine_pro.py stl --key "MinhaMarca" --prime 23 --layer 4 --mode primes --out sculpture.stl

# 5. Trilha musical palindrômica .WAV
python scripts/sator_engine_pro.py wav --key "MinhaMarca" --prime 23 --out melody.wav

# 6. Selo criptográfico anti-fraude (JSON auditável)
python scripts/sator_engine_pro.py sign --text "Contrato #2026-001" --prime 23
```

---

## Ecossistema Incluído no Repositório

| Arquivo | Função |
| :--- | :--- |
| `SKILL.md` + `scripts/sator_engine_pro.py` | Skill universal para agentes de IA (zero dependências) |
| `install.ps1` / `install.sh` | Instalador automático multi-IA |
| `studio/index.html` | **Sator Studio Pro**: interface web completa 2D/3D (`.SVG`, 4K `.PNG`, `.OBJ`, `.STL`, `.PLY`, Heightmap) |
| `blender_sator_addon.py` | Add-on nativo para Blender 3.6+ / 4.x (*Shift+A → Mesh → Sator Tensor Crystal*) |
| `ZENODO_PAPER.md` + `zenodo_metadata.json` | Artigo científico pronto para submissão no Zenodo (DOI) |

---

## Autoria & Licença
Criado por **[@watson9898](https://github.com/watson9898)**.  
Distribuído sob **CC-BY-4.0 / MIT** — livre para uso comercial, criativo, acadêmico e integração em projetos open-source.
