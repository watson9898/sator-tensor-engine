# Sator & OmniF$_p$ Tensor Engine (v3.3)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25776985.svg)](https://doi.org/10.5281/zenodo.25776985)
[![CI — Python Tests & Lean 4](https://github.com/watson9898/sator-tensor-engine/actions/workflows/ci.yml/badge.svg)](https://github.com/watson9898/sator-tensor-engine/actions/workflows/ci.yml)

> **Motor matemático determinístico sobre corpos finitos primos $\mathbb{F}_p$ (validado até $\mathbb{F}_{1.000.003}$ via LLL) para geração de treliças metamateriais 3D (`.STL`) e ligas atômicas (`.XYZ` / `POSCAR`) em qualquer geometria, com provas formais em Lean 4 e benchmark multifísico completo: Elementos Finitos 3D (`Ku=f` + CalculiX 2.22 Timoshenko B31), CFD em Meios Porosos 3D (TRT-LBM D3Q19), Física Atômica Bulk PBC (ASE/EMT `n=50`) e Showcase PBR em Blender 5.2.3.**

![Showcase Fotorrealista PBR em Blender 5.2.3 — 4 Arquiteturas OmniFp v3.1](docs/images/v31_blender_studio_hero.png)

---

## Objetivo Direto: O Que É e Para Que Isso Tudo Pode Ser Usado na Prática

Em termos simples e objetivos: **este projeto resolve um problema real de engenharia e ciência dos materiais — como distribuir diferentes espessuras de haste (ou diferentes elementos químicos) dentro de qualquer peça 3D sem que partes fracas se agrupem no mesmo lugar.**

### 4 Usos Práticos Diretos
1. **Peças Leves e Resistentes para Impressão 3D (`.STL` Sólido):** cria automaticamente estruturas internas em treliça graduada para **qualquer formato** — cubos, esferas, cilindros, toros, domos, cones ou **qualquer peça CAD/orgânica `.STL`/`.OBJ`** via `--shape mesh`. Evitando bolsões de hastes finas na **mesma massa**, reduz picos de tensão em até **`10,50%`** (`p = 0,032`) e aumenta a rigidez específica em todas as 6 geometrias testadas.
2. **Design de Implantes Porosos, Trocadores de Calor e Peças Aeroespaciais:** as topologias conformais de Fibonacci/$\pi$ (`fib_sphere`, `fib_cylinder` de Vogel, `fib_torus` de área uniforme) eliminam o efeito de degraus (*staircasing*) em curvas e reduzem em **37%** a irregularidade das hastes no toro.
3. **Modelagem de Ligas de Alta Entropia e Nanopartículas (`.XYZ` / VASP `POSCAR`):** gera estruturas atômicas 100% reproduzíveis em redes cristalinas reais (**SC**, **BCC**, **FCC**) com entropia de Shannon $\ge 99{,}96\%$ e ordem de curto alcance de Warren–Cowley controlável, prontas para OVITO, ASE, LAMMPS, MACE e CHGNet.
4. **Provas Formais e Geração Procedural Auditável:** cada lei algébrica central é verificada por máquina no kernel do **Lean 4** (0 erros, 0 `sorry`), permitindo auditoria independente e geração determinística de ativos 2D/3D (`.SVG`, `.OBJ`, `.STL`, `.WAV`) a partir de uma única chave.

---

## Guia de Leitura: O Que Significa Cada Símbolo e Letra

Se esta é a sua primeira leitura do projeto, esta tabela traduz **cada letra, símbolo matemático e sigla técnica** usada nas equações, tabelas e comandos abaixo para linguagem matemática padrão e direta:

### 1. Álgebra e Teoria dos Números
| Símbolo / Sigla | Nome Matemático Padrão | O que significa na prática |
| :--- | :--- | :--- |
| **$p$** | Número primo ($p \ge 5$) | Tamanho do conjunto de estados inteiros do modelo (ex.: $p = 23$, $p = 233$, $p = 1009$, $p = 2003$). Não existe teto fixo em 23. |
| **$\mathbb{F}_p$** | Corpo finito primo de ordem $p$ | Conjunto dos restos inteiros $\{0, 1, \dots, p-1\}$ com soma e multiplicação módulo $p$, onde todo elemento não nulo possui inverso multiplicativo. |
| **$s_0$** | Estado central (semente inicial) | Valor fixado na origem $(0,0,0)$ do tensor (no exemplo clássico em $\mathbb{F}_{23}$, $s_0 = 13$). |
| **$\Phi_p(u,v,w)$** | Função de campo linear sobre $\mathbb{F}_p$ | Regra que atribui um estado em $\mathbb{F}_p$ a cada ponto inteiro $(u,v,w) \in \mathbb{Z}^3$: $\Phi_p(u,v,w) = (a_0 u + a_1 v + a_2 w + s_0) \bmod p$. |
| **$(1, g, g^2)$** | Vetor gerador de Korobov | Vetor de pesos inteiros $(a_0, a_1, a_2)$ usado em $\Phi_p$ para espalhar estados idênticos de forma isotrópica em 3D. |
| **$\varphi$** | Razão áurea ($\approx 1{,}618034$) | Raiz positiva de $x^2 = x + 1$. Define o **ângulo áureo** $2\pi/\varphi^2 \approx 137{,}508^\circ$, usado para distribuir pontos sem linhas radiais fracas em círculos, cilindros e esferas. |
| **$\rho_3$** | Constante plástica ($\approx 1{,}324718$) | Raiz real de $x^3 = x + 1$ (a generalização cúbica 3D da razão áurea $\varphi$). Usada tanto para encontrar vetores ótimos em primos grandes ($\mathbb{F}_{233}$, $\mathbb{F}_{2003}$) quanto na compressão volumétrica 3D. |
| **$\pi$** | Constante pi ($\approx 3{,}141593$) | Razão entre circunferência e diâmetro; entra na parametrização angular de superfícies curvas (esferas, cilindros e toros). |
| **$\Sigma_{\text{ciclo}}$** | Soma invariante de ciclo | Soma exata dos valores ao longo de qualquer eixo central no ciclo completo de raio $p$: sempre igual a $s_0 + p(p+1)$. |

### 2. Geometria, Redes Cristalinas e Topologia
| Símbolo / Sigla | Nome Padrão | O que significa na prática |
| :--- | :--- | :--- |
| **$\Omega$ e $\partial\Omega$** | Domínio sólido 3D e sua fronteira | $\Omega$ é o volume da peça (esfera, cilindro, malha `.STL`, etc.) e $\partial\Omega$ é a sua superfície externa. |
| **$N$** | Número de nós (vértices) | Quantidade total de pontos/junções na treliça ou de átomos na estrutura cristalina. |
| **$\text{Deg}\ge$** | Grau mínimo do grafo | Menor número de hastes (conexões) ligadas a um único nó. Nossa **poda $k$-core** remove nós soltos garantindo $\text{Deg} \ge 2$. |
| **SC, BCC, FCC** | Redes cristalinas de Bravais | **SC** = Cúbica Simples ($Z=6$ vizinhos); **BCC** = Cúbica de Corpo Centrado ($Z=8$); **FCC** = Cúbica de Face Centrada ($Z=12$). |
| **$Z$** | Número de coordenação | Quantidade de vizinhos mais próximos de cada nó no interior da rede cristalina. |
| **$a$ e $d_{\min}$** | Parâmetro de rede e distância mínima | $a$ é o espaçamento básico da rede; $d_{\min}$ é a menor distância euclidiana entre dois nós que recebem o mesmo estado em $\mathbb{F}_p$. |
| **Limite de Hermite ($\gamma_3$)** | Teto teórico de empacotamento em 3D | Limite matemático absoluto para a maior separação $d_{\min}$ possível entre pontos idênticos em 3D: $d_{\min} \le 2^{1/6} p^{1/3} a$. |
| **$D_2$ e $D_{3d}$** | Grupos de simetria cristalográfica | $D_2$: bissimetria plana 2D (reflexões nas diagonais); $D_{3d}$: simetria 3D de ordem 12 (permutações dos eixos $x,y,z$ + inversão espacial). |
| **SDF** | Função de Distância com Sinal (*Signed Distance Function*) | Função matemática que retorna valor negativo dentro da peça, zero na superfície e positivo fora dela. Permite recortar qualquer formato 3D. |

### 3. Entropia, Ordem Local e Mecânica Estrutural (FEA)
| Símbolo / Sigla | Nome Padrão | O que significa na prática |
| :--- | :--- | :--- |
| **$k$** | Número de classes discretas | Quantidade de níveis de espessura de haste (em impressão 3D, ex.: $k=5$ ou $k=6$) ou de espécies químicas (em ligas atômicas). |
| **$H(\mathbb{F}_{23})$** ou **$H(23)$** | Entropia relativa de Shannon no corpo $\mathbb{F}_{23}$ | Mede de `0%` a `100%` quão uniformemente os 23 estados aparecem nos $N$ nós: $H_{\%}=100 \cdot \frac{-\sum p_i \log_2 p_i}{\log_2 23}$. Valor `100%` significa distribuição perfeitamente equilibrada. |
| **$H(k)$** | Entropia relativa de Shannon nas $k$ classes | Mesmo indicador aplicado após mapear os estados para as $k$ espessuras de haste (ex.: $H(5)$ para 5 espessuras). |
| **Dímero (autoligação)** | Par vizinho de mesmo estado | Ocorre quando dois nós conectados diretamente por uma haste têm exatamente a mesma classe. Quanto menos dímeros, menos aglomeração de hastes finas ou grossas. |
| **Anti-Aglomeração (%)** | Redução percentual de dímeros frente ao acaso | Mede quanto o algoritmo eliminou autoligações em comparação com uma distribuição aleatória de mesma composição (`100%` = zero dímeros). |
| **$\bar{\alpha}_{ii}$** | Parâmetro de ordem de curto alcance de Warren–Cowley | Métrica padrão de ciência dos materiais: $\alpha_{ii} = 0$ indica mistura aleatória; $\alpha_{ii} > 0$ indica repulsão entre iguais (anti-aglomeração); $\alpha_{ii} = +1$ indica ausência total de pares vizinhos idênticos. |
| **2-Opt** | Busca local determinística por troca de pares | Algoritmo que troca os rótulos de dois nós $(i,j)$ sempre que isso reduz o número de dímeros, mantendo o total de cada classe (e portanto $H(k)$) 100% inalterado. |
| **FEA ($Ku = f$)** | Análise por Elementos Finitos (Equilíbrio Estático) | Resolução exata do sistema linear de rigidez estrutural: $K$ é a matriz de rigidez global, $u$ é o vetor de deslocamentos dos nós e $f$ é o vetor de forças. |
| **$K/M$ e $\Delta K$** | Rigidez específica e ganho percentual de rigidez | $K/M$ mede a rigidez axial dividida pela massa total da peça (em massa idêntica). $\Delta K$ compara nossa treliça contra a média de 12 controles aleatórios de mesma massa. |
| **$\sigma_{\max}$** | Pico de tensão axial | Maior tensão mecânica suportada pela haste mais exigida da treliça. Reduzir $\sigma_{\max}$ diminui o risco de fratura prematura. |
| **Isotropia Triaxial** | Razão de uniformidade direcional ($\min K / \max K$) | Razão entre a menor e a maior rigidez ao comprimir a peça nos eixos $X$, $Y$ e $Z$ (`1.000` = comportamento mecânico idêntico nas 3 direções). |
| **Resíduo $\|Ku - f\| / \|f\|$** | Erro numérico relativo do solucionador | Mede a precisão da solução do sistema linear FEA (nossos resultados ficam abaixo de $5 \times 10^{-9}$, precisão de máquina). |
| **CV** | Coeficiente de variação ($\text{desvio padrão} / \text{média}$) | Mede a uniformidade do comprimento das hastes (quanto menor o CV, mais regulares são as barras da treliça). |
| **LLL** | Algoritmo de Lenstra–Lenstra–Lovász | Algoritmo de redução de base de reticulados que calcula a distância mínima exata $d_{\min}$ em milissegundos até para primos gigantes ($p > 10^6$). |
| **Quasicristal 6D (`icosa_qc`)** | Projeção *Cut-and-Project* $\mathbb{Z}^6 \to \mathbb{R}^3$ via $\varphi$ | Estrutura 3D com simetria icosaédrica (5-fold) e **zero planos cristalinos de clivagem** como o $(111)$. |
| **TPMS Gyroid (`gyroid`)** | Superfície Mínima Triplamente Periódica | Padrão-ouro industrial em impressão 3D ($\sin x\cos y + \sin y\cos z + \sin z\cos x = 0$), agora modulado pelo campo $\Phi_p$. |
| **$\lambda_2$ (Fiedler)** | Conectividade algébrica (2º autovalor do Laplaciano $L = D - W$) | Mede a resistência da treliça a gargalos estruturais (quanto maior $\lambda_2$, mais coesa a rede). |
| **$\omega_1$ e Gap Fonônico** | Frequência fundamental e faixa de bloqueio vibracional | Autovalores do problema modal $K\phi = \omega^2 M\phi$: mede rigidez dinâmica e capacidade de isolar vibrações. |
| **Timoshenko B31 / $\sigma_{\text{vM}}$** | Viga 3D com flexão, torção e cisalhamento (CalculiX 2.22) | Simulação física realista em PLA (não apenas barras articuladas), medindo tensão equivalente de von Mises $\sigma_{\text{vM}}$ (MPa). |

---

## Novidades da Versão 3.0 (LLL até $F_{1.000.003}$ · Quasicristal 6D · Gyroid · Espectro Fonônico · CalculiX Timoshenko B31)

1. **Algoritmo LLL de Redução de Reticulados (Zero Teto Numérico):**
   - Calcula $d_{\min}$ exato em tempo $O(1)$ para qualquer primo — validado em **$\mathbb{F}_{100.003}$** ($d_{\min}=48{,}01a$, `463.547` vizinhos livres, `92,1%` Hermite) e **$\mathbb{F}_{1.000.003}$** ($d_{\min}=104{,}00a$, **`4.712.472` vizinhos livres, `92,7%` Hermite**).
2. **Quasicristal Icosaédrico 3D (`icosa_qc`, 6D→3D via $\varphi$) + TPMS Gyroid (`gyroid`):**
   - **`icosa_qc`:** atingiu o **maior ganho de rigidez específica do projeto ($\Delta K = +2{,}39\%$)**, redução estatisticamente significativa do pico de tensão (**$\sigma_{\max} = +8{,}86\%$, $p = 0{,}0323$**) e isotropia triaxial **`0,9668`**.
   - **`gyroid` (TPMS):** padrão-ouro industrial modulado por $\Phi_{23}$ com **$100{,}00\%$ de anti-aglomeração (`0` dímeros vs. `161,7` aleatórios)** e $H(5) = 99{,}999\%$.
3. **Validação Física Real em Vigas de Timoshenko 3D (B31, CalculiX 2.22, PLA Iso-Massa):**
   - **`fib_cylinder` (Vogel):** rigidez B31 **`+2,08%`** (`19.013` vs. `18.625 N/mm`) e **redução de `15,68%` na tensão máxima de von Mises** (`0,97` vs. `1,15 MPa`, batendo 10/10 controles aleatórios)!
   - **`sphere_FCC`:** rigidez B31 **`+1,36%`** e redução de von Mises **`+4,82%`**.
   - **`icosa_qc`:** rigidez B31 **`+0,23%`** e redução de von Mises **`+1,48%`**.
4. **Teoria Espectral ($\lambda_2$ de Fiedler) & Dinâmica Modal Fonônica ($K\phi = \omega^2 M\phi$):**
   - **4/4 geometrias** ganharam conectividade algébrica de Fiedler (**`+2,42%` a `+4,04%`**) e frequência fundamental $\omega_1$ (**`+0,13%` a `+3,64%`**) na mesma massa, com gaps modais fonônicos de até **`37,3%`** (`fib_cylinder`).

![OmniFp v3.0 — Quasicristal Icosaédrico 6D, TPMS Gyroid e Redução LLL até F_1.000.003](docs/images/v30_quasicrystal_gyroid_lll.png)

![OmniFp v3.0 — Validação Física CalculiX 2.22 (Vigas Timoshenko B31) e Espectro Fonônico](docs/images/v30_calculix_spectral_proof.png)

---

## Novidades da Versão 2.2 (Compressão de Fibonacci/$\rho_3$ + Universalidade Total de Malhas)

1. **Estruturas Circulares e Esféricas com Compressão de Fibonacci e Constante Plástica $\rho_3$:**
   - **Cilindro Conformal de Vogel (`fib_cylinder`):** espiral de Fibonacci comprimida em área ($r_i = R\sqrt{(i+0{,}5)/n}$, $\theta_i = i\cdot 2\pi/\varphi^2$) com torção helicoidal áurea entre camadas. Superou o cilindro FCC em rigidez específica (`5.885` vs `5.868`) com metade das hastes, reduziu o pico de tensão $\sigma_{\max}$ em **`+5,85%`** ($n=30$) e atingiu isotropia triaxial de **`0,9788`**.
   - **Esfera Conformal Fibonacci+$\pi$ Comprimida (`fib_sphere`):** número de cascas adaptativo ao raio + compressão radial $(s/S)^{0{,}92}$ → aumentou a rigidez específica em **`+25,3%`** frente à v2.1 (`3.188 → 3.994`), com $\Delta K = +2{,}20\%$ e redução de tensão $\sigma_{\max} = +4{,}07\%$ ($n=30$).
   - **Esfera Volumétrica Plastic-$\rho_3$ (`plastic_sphere`):** compressão volumétrica por raiz cúbica ($r_i = R((i+0{,}5)/N)^{1/3}$) guiada pela Constante Plástica $\rho_3$ ($K/M = 4{,}188$, isotropia `0,9269`).
   - **Toro de Área Uniforme (`fib_torus`):** correção exata pelo Jacobiano de área do toro ($v + \frac{r}{R}\sin v = t$), reduzindo a distorção de comprimento das hastes (CV) em **37%** (`0.229 → 0.144`).
   - **Elipsoide Conformal (`fib_ellipsoid`).**
2. **Adaptador Universal para Qualquer Peça 3D (`.STL` ou `.OBJ`):**
   - Novo modo `--shape mesh --mesh-file minha_peca.stl` implementado em `numpy` puro (sem dependências externas), usando teste de paridade por traçado de raios vetorizado (Möller–Trumbore) com direção irracional para preencher **qualquer sólido fechado** com redes SC, BCC ou FCC sob o campo $\Phi_p$.
3. **Verificação Formal em Lean 4 (`lean/`, 3 módulos · 0 erros · 0 `sorry`):**
   - [`lean/OmniFpGeneral.lean`](lean/OmniFpGeneral.lean): provas paramétricas para **todo** primo $p$ (Obstrução de Paridade geral, uniformidade exata de $\Phi_p$, não-colisão cristalina e Invariante Universal $\Sigma_{\text{ciclo}} = s_0 + p(p+1)$ por indução).
   - [`lean/OmniF23Proofs.lean`](lean/OmniF23Proofs.lean): instância de referência $\mathbb{F}_{23}$ (zero dímeros simultâneo em SC/BCC/FCC e bola de exclusão de 92 vizinhos, $d_{\min} = 3a$, $94{,}0\%$ do limite de Hermite).
   - [`lean/SatorF23.lean`](lean/SatorF23.lean): simetria $D_{3d}$, fidelidade aos 3 planos centrais e obstrução de paridade em cubos ímpares.

---

## Resultados Verificados (v2.2.0)

### 1. Auditoria de Entropia e Anti-Aglomeração em 10 Geometrias (`omni-fp audit`)
Todas as 10 formas atingem **entropia $\ge 99{,}96\%$** e **zero dímeros no corpo primo $\mathbb{F}_{23}$**:

| Geometria / Rede | Nós ($N$) | Grau Mín. ($\text{Deg}\ge$) | Entropia $H(\mathbb{F}_{23})$ | Entropia $H(k)$ | Anti-Aglomeração | Warren–Cowley ($\bar{\alpha}_{ii}$) | Dímeros em $\mathbb{F}_{23}$ | Dímeros nas $k$ classes (Nosso vs. Aleatório) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Esfera (FCC, $k=5$)** | 1.253 | `6` | `99.999%` | `100.000%` | `79.51%` | `+0.795` | **`0`** | `269` vs `1310.0` |
| **Esfera Fib+$\pi$ Comprimida ($k=5$)** | 609 | `10` | `99.994%` | `100.000%` | `80.49%` | `+0.805` | **`0`** | `131` vs `659.0` |
| **Esfera Plastic-$\rho_3$ ($k=5$)** | 608 | `10` | `99.994%` | `99.999%` | `78.78%` | `+0.788` | **`0`** | `143` vs `669.1` |
| **Cilindro Vogel Fib+$\pi$ ($k=5$)** | 296 | `10` | `99.989%` | `99.999%` | `76.98%` | `+0.770` | **`0`** | `79` vs `344.9` |
| **Cilindro (BCC, $k=5$)** | 515 | `3` | `99.992%` | `100.000%` | `98.81%` | `+0.988` | **`0`** | `4` vs `332.3` |
| **Toro (SC, $k=6$)** | 248 | `2` | `99.976%` | `99.996%` | **`100.00%`** | **`+1.000`** | **`0`** | **`0`** vs `92.8` |
| **Toro Conformal Equal-Area ($k=6$)** | 180 | `6` | `99.962%` | `100.000%` | **`100.00%`** | **`+1.000`** | **`0`** | **`0`** vs `96.3` |
| **Domo Oco (FCC, $k=5$)** | 890 | `3` | `99.998%` | `100.000%` | `89.34%` | `+0.894` | **`0`** | `87` vs `813.5` |
| **Cone (BCC, $k=5$)** | 286 | `2` | `99.975%` | `99.999%` | `98.27%` | `+0.983` | **`0`** | `3` vs `167.8` |
| **Esfera Difeomórfica ($9^3$, $k=6$)** | 729 | `3` | `99.997%` | `99.999%` | **`100.00%`** | **`+1.000`** | **`0`** | **`0`** vs `324.2` |

### 2. Benchmark Físico por Elementos Finitos 3D em Massa Idêntica (`omni-fea --trials 30`)
Comparação controlada na **mesma geometria, mesma composição de classes e massa total exatamente idêntica** contra **$n = 30$ controles aleatórios** (com intervalo de confiança de 95% e $p$-valor empírico unilateral):

| Geometria (Treliça 3D) | Nós / Hastes | Rigidez $K/M$ (Nosso vs. Aleatório $\pm$ IC95%) | Ganho $\Delta K$ ($p$-valor) | Redução Pico $\sigma_{\max}$ ($p$-valor) | Isotropia Triaxial | Resíduo $\|Ku-f\|/\|f\|$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Esfera FCC** | 369 / 1.812 | `5.008` vs `4.946 ± 0.022` | **`+1.24%`** (`p=0.161`) | **`+10.50%`** (**`p=0.032*`**) | `0.9720` | `3.7e-9` |
| **Esfera Fib+$\pi$ Comprimida** | 324 / 1.792 | `3.994` vs `3.908 ± 0.019` | **`+2.20%`** (`p=0.097`) | **`+4.07%`** (`p=0.226`) | `0.8855` | `3.6e-9` |
| **Esfera Plastic-$\rho_3$** | 324 / 1.829 | `4.188` vs `4.124 ± 0.025` | **`+1.55%`** (`p=0.258`) | `-4.15%`* (`p=0.774`) | `0.9269` | `4.2e-9` |
| **Cilindro Vogel Fib+$\pi$** | 210 / 1.196 | `5.885` vs `5.866 ± 0.036` | **`+0.33%`** (`p=0.387`) | **`+5.85%`** (`p=0.194`) | **`0.9788`** | `2.6e-9` |
| **Cilindro FCC** | 489 / 2.372 | `5.868` vs `5.789 ± 0.024` | **`+1.36%`** (`p=0.194`) | **`+2.32%`** (`p=0.290`) | `0.9388` | `3.3e-9` |
| **Cubo FCC** | 365 / 1.728 | `10.250` vs `10.126 ± 0.039` | **`+1.23%`** (`p=0.226`) | **`+4.56%`** (`p=0.194`) | `0.9981` | `2.4e-9` |

*\*Nota transparente:* 6 de 6 geometrias superam a média aleatória em rigidez específica (teste de sinais binomial $p = 0{,}0156$), e 5 de 6 estão acima do limite superior do IC 95%. Na `sphere_FCC`, a redução de pico de tensão (`+10,50%`) é estatisticamente significativa ($p = 0{,}032 < 0{,}05$). A `plastic_sphere` atingiu a maior rigidez absoluta entre esferas conformais (`4.188`), mas teve maior variância local de haste (`CV=0.197` vs `0.150` da `fib_sphere`), explicando o pico local (`-4.15%`).

### Provas Visuais Reais (Geradas Diretamente pelo Motor v2.2 em 300 DPI)

![Prova Real 3D: Esfera FCC, Esfera Fib+Pi Comprimida, Cilindro Vogel e Toro Equal-Area](docs/images/v22_universal_3d_proof.png)

![Validação Física FEA 3D em Massa Idêntica com n=30 Controles Aleatórios](docs/images/v22_fea_statistical_proof.png)

![Escalabilidade Sem Teto Numérico: Korobov + Constante Plástica rho_3 até F_2003](docs/images/v22_hermite_scaling_proof.png)

### 3. Generalização para Corpos Primos Grandes (Sem Teto em $p = 23$)
| Corpo Primo $\mathbb{F}_p$ | Vetor $(a_0, a_1, a_2)$ | Distância Mínima $d_{\min}$ | Vizinhos Livres | % do Limite de Hermite | Invariante $\Sigma_{\text{ciclo}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **$\mathbb{F}_{23}$** | `(1, 3, 9)` *(Korobov)* | `3.00a` | `92` | **`94.0%`** | `565` |
| **$\mathbb{F}_{89}$** | `(1, 5, 25)` *(Korobov)* | `4.36a` | `340` | `87.0%` | `8.023` |
| **$\mathbb{F}_{233}$** | `(1, 176, 133)` *(Constante Plástica $\rho_3$)* | `6.40a` | `1.044` | **`92.7%`** | `54.535` |
| **$\mathbb{F}_{503}$** | `(1, 15, 225)` *(Korobov)* | `8.12a` | `2.204` | `91.0%` | `253.525` |
| **$\mathbb{F}_{1009}$** | `(1, 10, 100)` *(Korobov)* | `10.05a` | `4.168` | `89.3%` | `1.019.103` |
| **$\mathbb{F}_{2003}$** | `(1, 1513, 1140)` *(Constante Plástica $\rho_3$)* | `12.57a` | `8.288` | `88.8%` | `4.014.025` |
| **$\mathbb{F}_{100.003}$** | `(1, 48, 2304)` *(Korobov + LLL)* | `48.01a` | `463.547` | **`92.1%`** | `10.000.700.025` |
| **$\mathbb{F}_{1.000.003}$** | `(1, 104, 10816)` *(Korobov + LLL)* | `104.00a` | **`4.712.472`** | **`92.7%`** | `1.000.007.000.025` |

---

## O Que o Motor Faz na Prática

### 1. Metamateriais 3D & Impressão 3D (FDM / SLA / SLM)
Gera peças sólidas `.STL` estanques com hastes graduadas e base opcional (`--base-plate`) em **esferas, cilindros, toros, domos ocos, cones, cubos, elipsoides ou qualquer malha `.STL`/`.OBJ` externa**.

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

# 1. Auditoria universal (10 formas), escala até F_1009+ e benchmark físico FEA 3D
omni-fp audit
omni-fp scale
omni-fea --trials 30

# 2. Gerar treliças metamateriais sólidas .STL imprimíveis em 3D (com base plana)
omni-fp stl --shape fib_sphere --k 5 --radius 3.8 --base-plate --out fib_sphere.stl
omni-fp stl --shape fib_cylinder --k 5 --radius 3.5 --base-plate --out fib_cylinder.stl
omni-fp stl --shape plastic_sphere --k 5 --radius 3.6 --base-plate --out plastic_sphere.stl
omni-fp stl --shape mesh --mesh-file minha_peca.stl --lattice FCC --k 5 --out peca_trelica.stl

# 3. Exportar estrutura atômica .XYZ (OVITO / ASE / VESTA / MACE) ou VASP POSCAR
omni-fp xyz --shape cylinder --lattice BCC --k 5 --out cyl_bcc.xyz
omni-fp poscar --shape hollow_dome --lattice FCC --k 5 --out POSCAR_dome

# 4. Comandos clássicos D_3d (zero dependências)
sator-engine svg --key "MinhaMarca" --prime 23 --layer 6 --style mosaic --out brand.svg
sator-engine sign --text "Contrato #2026" --prime 1009
```

---

## Passo 5 (v3.1): Validação Multifísica — CFD 3D (TRT-LBM), Física Atômica (ASE/EMT `n=50`) e Vídeos MP4

| Domínio Físico | Software / Solver | Resultado Principal Verificado | Prova Visual & Vídeo |
| :--- | :--- | :--- | :--- |
| **Mecânica B31 (Flexão/Cisalhamento)** | **CalculiX 2.22** (PLA iso-massa) | `fib_cylinder`: **`-15,68%`** tensão von Mises (10/10 controles) e `+2,08%` rigidez | `v30_calculix_spectral_proof.png` |
| **CFD em Meios Porosos 3D** | **TRT-LBM D3Q19** ($\Lambda=3/16$, $48^3$) | `icosa_qc`: maior permeabilidade ($k_D S_v^2 = 0{,}5048$, $\tau_h = 1{,}031$); `gyroid`: **`1,4%`** zona estagnada ($31\times$ menor que esfera FCC) com iso-permeabilidade dentro do erro numérico ($7{,}43\%$) | `v31_cfd_lbm_flow_fields.png` + [`v31_cfd_flow_tomography.mp4`](docs/videos/v31_cfd_flow_tomography.mp4) |
| **Física Atômica Bulk PBC (HEA)** | **ASE 3.30.0 / EMT** (`Cu-Ni-Pd-Pt-Ag`, $N=256$, $n=50$) | **`-35,2%`** energia de mistura não-relaxada (`32,52` vs `50,17 meV/at`), **`-37,71%`** distorção elástica RMSD (**`p = 0,0196`** em 50/50) e **`~82%`** supressão de pares Ag–Ag em 1NN ($\alpha_{ii} = +0{,}82$) | `v31_atomistic_ase_emt_proof.png` + [`v31_atomistic_hea_300k.mp4`](docs/videos/v31_atomistic_hea_300k.mp4) |
| **Renderização Fotorrealista PBR** | **Blender 5.2.3 LTS** (Cycles/EEVEE PBR) | 4 geometrias em metais realistas + turntable 360° | `v31_blender_studio_hero.png` + [`v31_blender_360_turntable.mp4`](docs/videos/v31_blender_360_turntable.mp4) |

![CFD 3D TRT-LBM em Meios Porosos v3.1](docs/images/v31_cfd_lbm_flow_fields.png)
![Física Atômica Bulk PBC em Liga HEA Cu-Ni-Pd-Pt-Ag (ASE/EMT, n=50)](docs/images/v31_atomistic_ase_emt_proof.png)

> **Transparência Metodológica (*Honesty Gate*):** o cilindro confinado `fib_cylinder` apresentou $\Delta Q/Q = 65{,}63\%$ em CFD por ausência de *plenums* Z e foi excluído do ranking quantitativo de $k_D$; no módulo atomístico EMT, o ganho residual pós-BFGS ($\Delta E = -3{,}40\text{ meV/at}$, $d = -1{,}34$, $p = 0{,}137$) é uma tendência endotérmica ($\Delta E_{\text{mix}} > 0$ a $0\text{ K}$) que aguarda validação DFT/MACE na v3.2.

---

## Benchmark Competitivo v3.2 (vs. Sobol 3D, Halton 3D, Blue Noise & MC-SQS) + Kit Experimental 3D

- **Supressão Composicional em Baixo-$k$ ($S(k\to 0) = 0{,}1258$):** **~7× menor** que o controle aleatório (`0,8663`) e Sobol 3D (`0,8964`), alcançando **1º lugar em redução de pico de tensão FEA iso-massa** na Esfera FCC (`11,41` vs `12,81` Sobol / `13,30` Aleatório) e no Cilindro Vogel (`19,09` vs `19,54` Halton / `21,37` Aleatório).
- **Módulo `omnifp_sqs.py` (Compatível com `ASE`, modos `sqs` e `anti_cluster`):**
  - Em `N = 256` átomos (52/51/51/51/51), atinge **2NN RMS $|\alpha_{ij}| = 0{,}0096$** (superando MC-SQS `0,0107`) em **`186,8 ms`** (**3,5× mais rápido** que MC-SQS `645,9 ms`).
  - Em **`N = 108.000` átomos**, gera a supercélula determinística em **`28,4–35,7 ms`** com **1NN RMS $|\alpha_{ij}| = 0{,}00351$** (superando permutação aleatória `0,00363`). *Nota: otimiza pares 1NN/2NN (não tripletos/quadrupletos como ATAT `mcsqs`/`icet`).*
- **Kit Experimental de Impressão 3D Iso-Massa (`0,00%` variação):** `python scripts/export_experimental_test_kit.py` gera 4 cubos `30×30×30 mm` com placas planas para Bambu Studio / Instron (`35,75 g` PLA cada: `OmniFp`, `Random`, `Sobol3D`, `BlueNoise`).

![Benchmark Competitivo v3.2: Fator de Estrutura S(k) e FEA vs. Estado da Arte](docs/images/v32_sota_structure_factor_fea.png)
![Escalabilidade O(N) do omnifp_sqs até 108.000 Átomos vs. MC-SQS](docs/images/v32_omnifp_sqs_scaling_benchmark.png)

---

## Laboratório Multi-Material CalculiX 2.22 (v3.3 — Do PLA ao Inconel 718), Raio-X 3D & Atlas Industrial

- **Raio-X dos 4 `.STL` Iso-Massa (`35,75 g`):** expõe visualmente **47 dímeros fracos** no `OmniFp` vs. **254 no Aleatório** e **242 no Sobol 3D** (**5,4× menos bolsões fracos**).
- **FFT Periódica 3D ($N=32.768$):** atinge **$H = 3{,}01\times 10^{-3}$** no regime não-periódico ($p = 503 > L = 32$, efetivamente hiperuniforme) e $H = 2{,}40\times 10^{-5}$ na super-rede periódica ($p=23 < L=32$).
- **20 Simulações Elastoplásticas Reais (`NLGEOM + PLASTIC` B31, 5 Materiais):** `PLA`, `PA12-CF`, `AlSi10Mg`, `Ti-6Al-4V` e `Inconel 718` — o `OmniFp` reduz picos de tensão von Mises (`-1,2%` a `-3,8%` vs. Aleatório) e dano plástico em fadiga, com trade-off transparente de `-7%` a `-8,7%` em SEA monotônico no cubo compacto.
- **Atlas de 8 Indústrias do Mundo Real:** [`docs/APLICACOES_INDUSTRIAIS_MUNDO_REAL.md`](docs/APLICACOES_INDUSTRIAIS_MUNDO_REAL.md) (destaque imediato: implantes ortopédicos `Ti-6Al-4V`, estruturas térmicas/aeroespaciais `Inconel 718`/`AlSi10Mg` e metamateriais acústicos/fonônicos).
- **Novo Vídeo MP4 3D:** [`docs/videos/v33_calculix_plastic_collapse.mp4`](docs/videos/v33_calculix_plastic_collapse.mp4).

![Raio-X Interno dos 4 Cubos .STL Iso-Massa](docs/images/v33_stl_xray_weak_clusters.png)
![Laboratório Elastoplástico Multi-Material CalculiX 2.22](docs/images/v33_multimaterial_calculix_crash.png)

---

## Verificação Formal (Lean 4) & Testes Automatizados (`pytest`)

```bash
# Validar todos os 3 módulos formais no kernel do Lean 4 (sem Mathlib)
lean lean/SatorF23.lean
lean lean/OmniF23Proofs.lean
lean lean/OmniFpGeneral.lean

# Rodar suíte completa de testes automatizados (40 testes)
pytest -v

# Rodar auditorias multifísicas locais (0 tokens de IA)
omni-ccx --trials 10
python scripts/cfd_lbm_porous_audit.py
python scripts/atomistic_ase_emt_audit.py
blender --background --python scripts/blender_render_showcase.py

# Gerar pacote pronto para simulações pesadas (CFD OpenFOAM + MACE/LAMMPS — 0 tokens, aviso de disco incluso)
python scripts/export_heavy_sim_bundle.py --shape fib_cylinder --out-dir heavy_sim_bundle
```

> **Simulações Pesadas Opcionais (CFD Navier–Stokes & Dinâmica Molecular MACE/LAMMPS):**  
> Consulte o tutorial completo em [`docs/TUTORIAL_CFD_E_DINAMICA_MOLECULAR.md`](docs/TUTORIAL_CFD_E_DINAMICA_MOLECULAR.md) ou dê clique duplo em `EXECUTAR_SIMULACAO_PESADA_CFD_MD.bat` (inclui aviso explícito de 2 GB–20 GB de dados em disco, 0 tokens de IA e instruções para compilar `.exe` com PyInstaller).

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
│   ├── omni_f23_engine.py           # Motor Universal v3.1 (SDF, LLL, Quasicristal 6D, Gyroid, Fib+π/ρ_3, --shape mesh)
│   ├── fea_truss_benchmark.py       # Benchmark físico FEA 3D (rigidez direta Ku=f + Fiedler λ_2 + fonônico)
│   ├── calculix_timoshenko_audit.py # Auditoria física CalculiX 2.22 (vigas Timoshenko 3D B31)
│   ├── cfd_lbm_porous_audit.py      # Solver CFD 3D TRT-LBM D3Q19 em meios porosos + vídeo tomografia MP4
│   ├── atomistic_ase_emt_audit.py   # Relaxação atomística bulk PBC + MD 300 K (ASE/EMT HEA, n=50) + vídeo MP4
│   ├── blender_render_showcase.py   # Renders fotorrealistas PBR + turntable 360° MP4 (Blender 5.2.3)
│   ├── export_heavy_sim_bundle.py   # Empacotador OpenFOAM + MACE/LAMMPS (0 tokens, aviso de disco)
│   └── sator_engine_pro.py          # Motor CLI unificado (v1.0 zero-deps + subcomando omni)
├── docs/
│   ├── images/                      # Provas visuais 300 DPI (v2.2, v3.0, v3.1 CFD/ASE/Blender)
│   ├── videos/                      # 3 vídeos científicos MP4 (turntable PBR, tomografia CFD, MD 300 K)
│   └── TUTORIAL_CFD_E_DINAMICA_MOLECULAR.md
├── tests/
│   └── test_sator_and_omni.py       # Suíte pytest (40 testes: teoremas, formas, LLL, FEA, TRT-LBM, ASE)
├── studio/index.html                # Studio Pro v3.1 (Visualizador 3D + Brand + Lean 4)
├── blender_sator_addon.py           # Add-on Blender v3.1 (Sator Crystal D_3d + OmniF_p Metamaterial)
├── ZENODO_PAPER.md                  # Artigo científico v3.1 com Glossário Completo e Honesty Gate
├── zenodo_metadata.json             # Metadados Zenodo v3.1.0
├── SKILL.md                         # Manifesto da Skill v3.1
└── install.sh / install.ps1         # Instaladores multi-IA
```

---

## Licença & Citação

Distribuído sob licença **CC-BY 4.0** / Código aberto. Consulte [`ZENODO_PAPER.md`](ZENODO_PAPER.md) e [`zenodo_metadata.json`](zenodo_metadata.json) para citação acadêmica da versão **3.3.0**.
