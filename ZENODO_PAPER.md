# Do Quadrado de Sator ao Teorema do Invariante Universal em $\mathbb{F}_p$: Arquitetura Posicional de 9 Órbitas, Elevação Tensorial $D_{3d}$ e Aplicações Multidisciplinares

**Autor / Criador:** watson9898 (https://github.com/watson9898/sator-tensor-engine)  
**Tipo de Trabalho:** Preprint Interdisciplinar / Artigo Metodológico (Pronto para Submissão no Zenodo)  
**Áreas:** Matemática Discreta · Álgebra Modular ($\mathbb{F}_p$) · Computação Gráfica Procedural · Teoria da Informação · História da Ciência  
**Palavras-chave:** Quadrado de Sator; Matrizes Bissimétricas; Corpos Finitos Primos $\mathbb{F}_p$; Grupo Cristalográfico $D_{3d}$; Teorema do Invariante Universal; Entropia de Shannon; Geração Procedural 3D; Assinatura Geométrica.

---

## Resumo

Este trabalho reconstrói o percurso histórico e matemático que parte do artefato epigráfico mais antigo de simetria bidimensional do Ocidente — o **Quadrado de Sator** ($5 \times 5$, Pompeia, pré-79 d.C.) — e o formaliza como um motor computacional generalizável sobre qualquer corpo finito primo $\mathbb{F}_p$. Demonstramos que a restrição de bissimetria ($D_2$, ordem 4) reduz os 25 graus de liberdade de uma grade $5 \times 5$ a exatamente **9 órbitas independentes** (9 sementes), suficientes para determinar univocamente expansões 2D arbitrárias por diferenças finitas modulares e sua elevação harmônica para um tensor cúbico 3D $C_n(x,y,z)$ invariante sob o **grupo pontual cristalográfico $D_{3d}$ (ordem 12)**.

Apresentamos e validamos computacionalmente quatro resultados centrais:
1. **Teorema do Invariante Universal em $\mathbb{F}_p$:** na camada de ciclo completo $m = p$ (ordem $2p+1$), todos os 13 eixos que atravessam a origem no espaço 3D (3 ortogonais, 6 diagonais de plano e 4 diagonais espaciais) convergem simultaneamente para a mesma soma exata $\Sigma_{\text{ciclo}} = s_0 + p(p+1)$. Em $\mathbb{F}_{23}$ com $s_0 = 13$, obtém-se exatamente $\Sigma = 565$.
2. **Transição Dimensional de Cobertura (2D $\to$ 3D):** em $\mathbb{F}_{23}$, a grade 2D $9 \times 9$ cobre $16/23$ estados (deixando 7 estados ausentes: $\{2, 4, 7, 9, 11, 16, 22\}$), enquanto a elevação harmônica 3D ($9^3 = 729$ células) fecha integralmente $23/23$ estados com entropia de Shannon em $95{,}08\%$ do máximo teórico ($\log_2 23 = 4{,}5236$ bits).
3. **Estrutura Prima e Onda Radial:** no cubo $C_n$ em $\mathbb{F}_{23}$, as somas volumétricas de $11^3$ ($16.411$) e $13^3$ ($26.251$) são números primos, a diagonal espacial secundária atravessa 6 somas primas consecutivas ($73 \to 107 \to 113 \to 137 \to 179 \to 193$), e a densidade de primos nas cascas 3D exibe oscilação par/ímpar persistente em torno do equilíbrio $39{,}13\%$.
4. **Aplicações Práticas e Engenharia:** demonstramos o uso direto da metodologia como gerador procedural 3D (compressão determinística de $81:1$ em $9^3$ até $11.536:1$ em $47^3$, exportável para `.OBJ`), sistema de assinatura geométrica/watermarking em $\mathbb{F}_p$ (exportável em `.SVG`/`.PNG`) e grade de amostragem simétrica de alta entropia.

---

## Abstract

This paper bridges the historical analysis of the ancient Roman **Sator Square** ($5 \times 5$, Pompeii, pre-79 CE) with a generalized computational framework for bisymmetric modular expansion and 3D harmonic tensor lifting over any prime finite field $\mathbb{F}_p$. We show that $D_2$ bisymmetry collapses the 25 cells of a $5 \times 5$ matrix into exactly **9 independent orbits**, which deterministically generate arbitrarily large 2D lattices and 3D cubic tensors $C_n(x,y,z)$ invariant under the **crystallographic point group $D_{3d}$ (order 12)**. We prove and computationally verify the **Universal Cycle Invariant Theorem** $\Sigma_{\text{ciclo}} = s_0 + p(p+1)$ across all 13 central 3D axes at shell $m = p$ (yielding $565$ for $\mathbb{F}_{23}$), document the 2D-to-3D dimensional completeness transition, and deliver open-source engineering applications in procedural 3D geometry (`.OBJ`), deterministic geometric signatures (`.SVG`/`.PNG`), and symmetric high-entropy sampling.

---

## 1. História: Do Artefato de Pompeia à Formalização em $\mathbb{F}_{23}$

O Quadrado de Sator (*SATOR–AREPO–TENET–OPERA–ROTAS*) é o mais antigo palíndromo bidimensional conhecido na cultura ocidental, com exemplares arqueológicos escavados em Pompeia (anteriores à erupção do Vesúvio em 79 d.C., na forma *ROTAS*) e em Dura-Europos (Síria, c. 200 d.C.).

Um detalhe histórico decisivo para a modelagem matemática é que o alfabeto latino clássico do século I d.C. possuía exatamente **23 letras** (`A B C D E F G H I K L M N O P Q R S T V X Y Z`, sem as separações modernas de `J`, `U` e `W`). Como $23$ é um número primo, o mapeamento posicional $f: \Sigma_{23} \to \{1, \dots, 23\}$ insere naturalmente o artefato no **corpo finito primo $\mathbb{F}_{23}$**, onde toda diferença não nula gera um ciclo completo de período $23$.

Sob essa codificação, a matriz $5 \times 5$ assume a forma numérica com soma total palindrômica $303$, somas de linhas/colunas palindrômicas ($69, 52, 61, 52, 69$) e centro único $s_0 = 13$ (`N`).

---

## 2. Por Que Exatamente 9 Sementes? (Decomposição em Órbitas $D_2$)

Uma matriz $5 \times 5$ genérica possui $25$ entradas independentes. Entretanto, ao impor a **bissimetria** (invariância sob transposição e rotação de $180^\circ$, correspondendo ao grupo diedral $D_2$ de ordem 4):

$$M(r,c) = M(c,r) = M(-c,-r) = M(-r,-c), \quad r,c \in \{-2,-1,0,+1,+2\}$$

as 25 posições se particionam em exatamente **9 órbitas disjuntas**:

| Órbita | Representante $(r,c)$ | Multiplicidade | Valor Sator ($\mathbb{F}_{23}$) | Papel Geométrico |
| :--- | :---: | :---: | :---: | :--- |
| $\mathcal{O}_0$ | $(0,0)$ | **1** | 13 (`N`) | Centro de inversão (única órbita ímpar) |
| $\mathcal{O}_1$ | $(-1,0)$ | **4** | 5 (`E`) | Anel interno da cruz ortogonal |
| $\mathcal{O}_2$ | $(-2,0)$ | **4** | 19 (`T`) | Pontas da cruz (define passo $\Delta = +14$) |
| $\mathcal{O}_3$ | $(-1,-1)$ | **2** | 17 (`R`) | Diagonal principal interna |
| $\mathcal{O}_4$ | $(-2,-2)$ | **2** | 18 (`S`) | Diagonal principal externa (define passo $+1$) |
| $\mathcal{O}_5$ | $(-1,+1)$ | **2** | 15 (`P`) | Diagonal secundária interna |
| $\mathcal{O}_6$ | $(-2,+2)$ | **2** | 17 (`R`) | Diagonal secundária externa (define passo $+2$) |
| $\mathcal{O}_7$ | $(-2,-1)$ | **4** | 1 (`A`) | Quadrante de borda esquerda |
| $\mathcal{O}_8$ | $(-2,+1)$ | **4** | 14 (`O`) | Quadrante de borda direita |

**Verificação:** $1 + (4 \times 2) + (4 \times 4) = 1 + 8 + 16 = 25$ células.  
Portanto, **9 parâmetros são o mínimo matemático absoluto** para definir qualquer núcleo bissimétrico $5 \times 5$. Na expansão 3D para $9 \times 9 \times 9$ ($729$ voxels), isso representa uma compressão determinística de **$81:1$**; em $47^3$ ($103.823$ voxels), a taxa atinge **$11.536:1$**.

---

## 3. Operadores de Expansão 2D e Elevação Harmônica 3D

### 3.1 Expansão 2D em $\mathbb{F}_p$
Dado um módulo primo $p$ e o operador de redução $\phi_p(u) = ((u - 1) \bmod p) + 1 \in \{1, \dots, p\}$, cada nova camada concêntrica $m \ge 3$ propaga a primeira diferença finita local ao longo das diagonais e prolongamentos horizontais, fechando as linhas de borda $r = \pm m$ por transposição e inversão bissimétrica:
$$M(-m, c) = M(c, -m), \quad M(+m, c) = M(-m, -c)$$

### 3.2 Elevação Harmônica 2D $\to$ 3D ($D_{3d}$)
O tensor tridimensional $C(x,y,z)$ acopla os três planos ortogonais centrais ao eixo gerador $T(u) = M(u,0)$ centrado em $s_0 = M(0,0)$:
$$C(x,y,z) = \phi_p\Big(M(x,y) + M(x,z) + M(y,z) - T(x) - T(y) - T(z) + s_0\Big)$$

Esta construção garante:
- **Fidelidade aos planos:** $C(x,y,0) = M(x,y)$.
- **Simetria cristalográfica $D_{3d}$ (ordem 12):** invariância exata sob todas as 6 permutações de $(x,y,z)$ e sob inversão espacial $(-x,-y,-z)$.

---

## 4. Teorema do Invariante Universal em $\mathbb{F}_p$

**Teorema:** *Seja $C(x,y,z)$ um tensor harmônico bissimétrico sobre um corpo finito primo $\mathbb{F}_p$ com centro $s_0 = M(0,0)$. Para todo eixo radial que atravessa a origem com passo modular $\Delta \not\equiv 0 \pmod p$, a soma acumulada na camada de ciclo completo $m = p$ (ordem $2p+1$) é independente do passo $\Delta$ e vale exatamente:*

$$\Sigma_{\text{ciclo}}(m=p) = s_0 + 2 \sum_{k=1}^{p} k = s_0 + p(p+1)$$

**Demonstração:** Como $p$ é primo e $\Delta \not\equiv 0 \pmod p$, o conjunto $\{ \phi_p(s_0 + k\Delta) \mid k = 1, \dots, p \}$ percorre todos os $p$ elementos de $\{1, \dots, p\}$ exatamente uma vez (bijeção no grupo aditivo $\mathbb{Z}_p$). Pela simetria de inversão central, ambos os braços do eixo somam $\frac{p(p+1)}{2}$. Somando os dois braços ao centro $s_0$, obtém-se $s_0 + p(p+1)$. $\blacksquare$

**Validação Computacional (`sator_engine.py`):**
- $\mathbb{F}_{11}$ ($s_0 = 9$): $\Sigma = 9 + 11 \times 12 = 141$ (`D1 = D2 = Eixo = 141`)
- $\mathbb{F}_{17}$ ($s_0 = 1$): $\Sigma = 1 + 17 \times 18 = 307$ (`D1 = D2 = Eixo = 307`)
- $\mathbb{F}_{23}$ (Sator, $s_0 = 13$): $\Sigma = 13 + 23 \times 24 = \mathbf{565}$ (simultâneo nos 13 eixos 3D)
- $\mathbb{F}_{29}$ ($s_0 = 28$): $\Sigma = 28 + 29 \times 30 = 898$ (`D1 = D2 = Eixo = 898`)

---

## 5. Resultados Verificados em $\mathbb{F}_{23}$ e Epistemologia

| Escala | Células | Soma Total | Estados | Entropia $H$ (% máx.) | Marco Estrutural |
| :--- | :---: | :---: | :---: | :---: | :--- |
| $5 \times 5$ (2D) | 25 | 303 | 8/23 | 63,75% | Núcleo histórico |
| $9 \times 9$ (2D) | 81 | 1.025 | 16/23 | 86,62% | Bordas somam 119; 7 estados ausentes |
| $15 \times 15$ (2D) | 225 | **2.711 (primo)** | **23/23** | 98,17% | Completude 2D |
| $47 \times 47$ (2D) | 2.209 | 26.493 | 23/23 | **99,98%** | Invariante Universal 565 |
| $9^3$ (3D) | 729 | 8.841 | **23/23** | 95,08% | 7 estados ausentes em 2D emergem em 3D |
| $11^3$ (3D) | 1.331 | **16.411 (primo)** | 23/23 | 96,57% | Diagonal $D_2^{(3D)} = 137$ (primo) |
| $13^3$ (3D) | 2.197 | **26.251 (primo)** | 23/23 | 98,40% | Diagonal $D_2^{(3D)} = 179$ (primo) |

**Nota Epistemológica (Tabela Periódica):** Embora o mapeamento $Z \in \{1,\dots,23\}$ revele o ponto fixo único do Fósforo ($P = 15$ no alfabeto latino clássico) e coincidências com o Período 8 ($Z = 119\text{–}172$), não há evidência histórica de conhecimento químico antigo perdido. Os fenômenos emergem de propriedades reais da álgebra modular em $\mathbb{F}_{23}$ acopladas a viés de múltiplos testes.

---

## 6. Aplicações Práticas e Domínios de Uso

1. **Computação Gráfica & Game Dev (`.OBJ` Procedural):** Geração determinística de cristais, voxels e arquiteturas simétricas $D_{3d}$ a partir de apenas 9 bytes de semente.
2. **Design Generativo & Criptografia Visual (`.SVG`/`.PNG`):** Conversão de chaves/nomes em brasões geométricos únicos com prova matemática verificável ($\Sigma = s_0 + p(p+1)$).
3. **Simulações Físicas & Amostragem Simétrica:** Grades quasi-aleatórias balanceadas que atingem $>99{,}5\%$ da entropia máxima preservando simetria espacial exata.
4. **Educação & Pesquisa em Álgebra Discreta:** Laboratório visual interativo para ensino de corpos finitos $\mathbb{F}_p$, teoria de grupos ($D_2 \to D_{3d}$) e entropia de Shannon.

---

## 7. Referências e Reprodutibilidade

Todo o código-fonte (`sator_engine.py`), metadados (`zenodo_metadata.json`) e o laboratório interativo (`index.html`) acompanham este manuscrito para reprodução 100% determinística.

- Della Corte, M. (1936). *Il crittogramma del Pater Noster rinvenuto a Pompei*. Rendiconti della Pontificia Accademia Romana di Archeologia.
- Sheldon, R. M. (2003). *The Sator Rebus: An Unsolved Cryptogram?*. Cryptologia, 27(3), 233–287.
- Pyykkö, P. (2011). *A suggested periodic table up to Z ≤ 172, based on Dirac–Fock calculations*. Physical Chemistry Chemical Physics, 13, 161–168.
- Shannon, C. E. (1948). *A Mathematical Theory of Communication*. Bell System Technical Journal, 27, 379–423.
