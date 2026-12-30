/-
  SatorF23.lean — Formalização e Programação Exata em Lean 4 (sem Mathlib)
  1. Verificação formal 100% exata do tensor bissimétrico Cₙ em F₂₃ (simetria D₃d)
  2. Prova do Teorema da Obstrução de Paridade em cubos ímpares
  3. Construção e prova formal do tensor C*₂₃ com 100% de entropia e 0 dímeros
  4. Motor executável em aritmética inteira exata (#eval)
-/

namespace SatorF23

-- ============================================================================
-- BLOCO 1: Corpo Finito F₂₃ (Aritmética 100% Exata sem Ponto Flutuante)
-- ============================================================================

abbrev F23 := Fin 23

def fZero : F23 := ⟨0, by decide⟩
def fOne  : F23 := ⟨1, by decide⟩
def f13   : F23 := ⟨13, by decide⟩

def fAdd (a b : F23) : F23 := ⟨(a.val + b.val) % 23, Nat.mod_lt _ (by decide)⟩
def fNeg (a : F23) : F23   := ⟨(23 - a.val) % 23, Nat.mod_lt _ (by decide)⟩
def fSub (a b : F23) : F23 := fAdd a (fNeg b)

/-- Converte F₂₃ (0..22) para o rótulo clássico (1..23, onde 0 ↦ 23). -/
def fVal (a : F23) : Nat := if a.val == 0 then 23 else a.val

theorem fAdd_comm (a b : F23) : fAdd a b = fAdd b a := by
  apply Fin.ext; dsimp [fAdd]; rw [Nat.add_comm]

theorem fAdd_assoc (a b c : F23) : fAdd (fAdd a b) c = fAdd a (fAdd b c) := by
  apply Fin.ext; dsimp [fAdd]
  rw [Nat.mod_add_mod, Nat.add_mod_mod, Nat.add_assoc]

theorem fAdd_zero (a : F23) : fAdd a fZero = a := by
  apply Fin.ext; dsimp [fAdd, fZero]; simp [Nat.mod_eq_of_lt a.isLt]

theorem fZero_add (a : F23) : fAdd fZero a = a := by
  rw [fAdd_comm, fAdd_zero]

theorem fAdd_right_comm (a b c : F23) : fAdd (fAdd a b) c = fAdd (fAdd a c) b := by
  rw [fAdd_assoc, fAdd_comm b c, ← fAdd_assoc]

theorem fAdd_cancel_pair (a b c d : F23) :
    fAdd (fAdd a b) (fAdd c d) = fAdd (fAdd a c) (fAdd b d) := by
  rw [fAdd_assoc, ← fAdd_assoc b c d, fAdd_comm b c, fAdd_assoc c b d, ← fAdd_assoc]

-- Leis de grupo verificadas exaustivamente pelo kernel do Lean 4
theorem fAdd_fNeg        : ∀ a : F23, fAdd a (fNeg a) = fZero := by decide
theorem fNeg_fAdd_cancel : ∀ a : F23, fAdd (fNeg a) a = fZero := by decide
theorem fNeg_fAdd        : ∀ a b : F23, fNeg (fAdd a b) = fAdd (fNeg a) (fNeg b) := by decide
theorem fAdd_fSub_cancel : ∀ a b : F23, fAdd a (fSub b a) = b := by decide
theorem fSub_fAdd_left   : ∀ a b : F23, fSub (fAdd a b) a = b := by decide
theorem fAdd_one_ne      : ∀ a : F23, fAdd a fOne ≠ a := by decide

-- ============================================================================
-- BLOCO 2: Provas Formais do Método Harmônico Cₙ (Simetria D₃d e Invariantes)
-- ============================================================================

/-- Elevação harmônica 2D → 3D sobre qualquer matriz bissimétrica M : ℤ × ℤ → F₂₃. -/
def C (M : Int → Int → F23) (x y z : Int) : F23 :=
  let s0  := M 0 0
  let pos := fAdd (fAdd (M x y) (M x z)) (M y z)
  let neg := fAdd (fAdd (M x 0) (M y 0)) (M z 0)
  fAdd (fSub pos neg) s0

/-- 1. Fidelidade exata ao plano central z = 0: C(x, y, 0) = M(x, y). -/
theorem C_plane_xy (M : Int → Int → F23) (x y : Int) :
    C M x y 0 = M x y := by
  dsimp [C, fSub]
  rw [fAdd_assoc (M x y) (M x 0) (M y 0)]
  rw [fNeg_fAdd (fAdd (M x 0) (M y 0)) (M 0 0)]
  rw [fAdd_assoc (M x y) (fAdd (M x 0) (M y 0)) _]
  rw [← fAdd_assoc (fAdd (M x 0) (M y 0)) _ _]
  rw [fAdd_fNeg, fZero_add, fAdd_assoc, fNeg_fAdd_cancel, fAdd_zero]

/-- 2. Geradores de S₃ (ordem 6): invariância sob troca (x ↔ y) e (y ↔ z). -/
theorem C_symm_xy (M : Int → Int → F23) (h_sym : ∀ a b, M a b = M b a) (x y z : Int) :
    C M y x z = C M x y z := by
  dsimp [C]
  rw [h_sym y x, fAdd_right_comm (M x y) (M y z) (M x z), fAdd_comm (M y 0) (M x 0)]

theorem C_symm_yz (M : Int → Int → F23) (h_sym : ∀ a b, M a b = M b a) (x y z : Int) :
    C M x z y = C M x y z := by
  dsimp [C]
  rw [h_sym z y, fAdd_comm (M x z) (M x y), fAdd_right_comm (M x 0) (M z 0) (M y 0)]

/-- 3. Inversão espacial P: C(-x, -y, -z) = C(x, y, z).
       Junto com S₃, prova invariância exata sob o grupo cristalográfico D₃d (ordem 12). -/
theorem C_inversion (M : Int → Int → F23) (h_inv : ∀ a b, M (-a) (-b) = M a b) (x y z : Int) :
    C M (-x) (-y) (-z) = C M x y z := by
  have h_ax : ∀ u : Int, M (-u) 0 = M u 0 := fun u => by simpa using h_inv u 0
  dsimp [C]
  rw [h_inv x y, h_inv x z, h_inv y z, h_ax x, h_ax y, h_ax z]

/-- 4. Leis fechadas das diagonais espaciais 3D: passos exatos +7 e +9 (mod 23). -/
def dMain : F23 := ⟨1, by decide⟩
def dAnti : F23 := ⟨2, by decide⟩
def dAxis : F23 := ⟨14, by decide⟩

theorem space_diag1_step :
    fSub (fAdd (fAdd dMain dMain) dMain) (fAdd (fAdd dAxis dAxis) dAxis) = ⟨7, by decide⟩ := by
  decide

theorem space_diag2_step :
    fSub (fAdd (fAdd dMain dAnti) dAnti) (fAdd (fAdd dAxis dAxis) dAxis) = ⟨9, by decide⟩ := by
  decide

/-- 5. Invariante Universal 565 no ciclo m = 23 (ordem 47):
       provado simultaneamente para TODOS os 22 passos não nulos d ∈ F₂₃ˣ
       (eixos +14, diag. 2D +1/+2 e diag. 3D +7/+9). -/
def axisCycleSum (d : F23) : Nat :=
  13 + 2 * ((List.range 23).map fun k =>
    fVal ⟨(13 + (k + 1) * d.val) % 23, Nat.mod_lt _ (by decide)⟩).foldl (· + ·) 0

theorem universal_cycle_565 :
    ∀ d : F23, d.val ≠ 0 → axisCycleSum d = 565 := by
  decide

-- ============================================================================
-- BLOCO 3: Teorema da Obstrução de Paridade (Por que Cₙ ímpar não atinge 100%)
-- ============================================================================

theorem odd_cube_is_odd (n : Nat) (h : n % 2 = 1) : (n * n * n) % 2 = 1 := by
  simp [Nat.mul_mod, h]

/-- Prova formal: em qualquer cubo ímpar de volume n³ = 23·q com simetria de inversão
    (onde todo estado c ≠ C(0,0,0) possui contagem par), a distribuição perfeitamente
    uniforme (count_c = q) gera contradição lógica (False). -/
theorem parity_obstruction_odd_cube (n q count_c : Nat)
    (h_odd : n % 2 = 1)
    (h_vol : n * n * n = 23 * q)
    (h_even_orbit : count_c % 2 = 0)
    (h_uniform : count_c = q) : False := by
  have h1 : (n * n * n) % 2 = 1 := odd_cube_is_odd n h_odd
  rw [h_vol, ← h_uniform] at h1
  simp [Nat.mul_mod, h_even_orbit] at h1

-- ============================================================================
-- BLOCO 4: Método de 100% de Precisão — Tensor Perfeito C*₂₃ em F₂₃³
-- ============================================================================

/-- Tensor Perfeito C*(x, y, z) = (x + y + z + 13) mod 23 sobre (Fin 23)³. -/
def C_perfect (x y z : F23) : F23 :=
  fAdd (fAdd (fAdd x y) f13) z

/-- 1. UNIFORMIDADE 100,0000% (Entropia Máxima H = log₂ 23 exata):
       Para cada par (x, y) e cada estado alvo s ∈ F₂₃, existe um ÚNICO z tal que
       C*(x, y, z) = s. Logo cada um dos 23 estados ocorre EXATAMENTE 23² = 529 vezes. -/
theorem perfect_unique_z (x y s : F23) :
    ∃ z : F23, C_perfect x y z = s ∧ ∀ z' : F23, C_perfect x y z' = s → z' = z := by
  let base := fAdd (fAdd x y) f13
  refine ⟨fSub s base, ?_, ?_⟩
  · exact fAdd_fSub_cancel base s
  · intro z' hz'
    dsimp [C_perfect] at hz'
    have h := fSub_fAdd_left base z'
    rw [hz'] at h
    exact h.symm

/-- 2. FORTALECIMENTO ESTRUTURAL 100% (Zero Dímeros em todas as 3 direções):
       Nenhum par de vizinhos imediatos em X, Y ou Z compartilha o mesmo estado,
       mesmo com condições periódicas de contorno (α_ii = +1 exato). -/
theorem perfect_zero_dimers_x (x y z : F23) :
    C_perfect (fAdd x fOne) y z ≠ C_perfect x y z := by
  dsimp [C_perfect]
  rw [fAdd_right_comm x fOne y, fAdd_right_comm (fAdd x y) fOne f13,
      fAdd_right_comm (fAdd (fAdd x y) f13) fOne z]
  exact fAdd_one_ne _

theorem perfect_zero_dimers_y (x y z : F23) :
    C_perfect x (fAdd y fOne) z ≠ C_perfect x y z := by
  dsimp [C_perfect]
  rw [← fAdd_assoc x y fOne, fAdd_right_comm (fAdd x y) fOne f13,
      fAdd_right_comm (fAdd (fAdd x y) f13) fOne z]
  exact fAdd_one_ne _

theorem perfect_zero_dimers_z (x y z : F23) :
    C_perfect x y (fAdd z fOne) ≠ C_perfect x y z := by
  dsimp [C_perfect]
  rw [← fAdd_assoc]
  exact fAdd_one_ne _

/-- 3. Simetria S₃ (permutação dos eixos) + Simetria CP (inversão conjugada). -/
theorem perfect_symm_xy (x y z : F23) : C_perfect y x z = C_perfect x y z := by
  dsimp [C_perfect]; rw [fAdd_comm y x]

theorem perfect_symm_yz (x y z : F23) : C_perfect x z y = C_perfect x y z := by
  dsimp [C_perfect]
  rw [fAdd_right_comm (fAdd x z) f13 y, fAdd_right_comm x z y,
      fAdd_right_comm (fAdd x y) z f13]

theorem perfect_CP_inversion (x y z : F23) :
    fAdd (C_perfect (fNeg x) (fNeg y) (fNeg z)) (C_perfect x y z) = ⟨3, by decide⟩ := by
  dsimp [C_perfect]
  rw [fAdd_cancel_pair, fNeg_fAdd_cancel z, fAdd_zero]
  rw [fAdd_cancel_pair (fAdd (fNeg x) (fNeg y)) f13 (fAdd x y) f13]
  rw [fAdd_cancel_pair (fNeg x) (fNeg y) x y]
  rw [fNeg_fAdd_cancel x, fNeg_fAdd_cancel y, fAdd_zero, fZero_add]
  decide

-- ============================================================================
-- BLOCO 5: Programação Executável Exata em Lean 4 (Cálculo de Mₙ, C₉ e C*₂₃)
-- ============================================================================

def M5 : Array (Array Nat) := #[
  #[18,  1, 19, 14, 17],
  #[ 1, 17,  5, 15, 14],
  #[19,  5, 13,  5, 19],
  #[14, 15,  5, 17,  1],
  #[17, 14, 19,  1, 18]
]

/-- Passo de diferença finita mod 23 em Nat puro (zero underflow). -/
def mod23Step (a b : Nat) : Nat := ((2 * a + 23 - b - 1) % 23) + 1

def stepExpand (M : Array (Array Nat)) : Array (Array Nat) :=
  let oldN := M.size
  let midRows := M.map fun row =>
    let lVal := mod23Step row[0]! row[1]!
    let rVal := mod23Step row[oldN - 1]! row[oldN - 2]!
    #[lVal] ++ row ++ #[rVal]
  let dM := (M[0]![0]! % 23) + 1
  let dA := ((M[0]![oldN - 1]! + 1) % 23) + 1
  let topRow := #[dM] ++ (midRows.map fun r => r[0]!) ++ #[dA]
  #[topRow] ++ midRows ++ #[topRow.reverse]

def buildM (maxM : Nat) : Array (Array Nat) :=
  if maxM ≤ 2 then M5
  else (List.range (maxM - 2)).foldl (fun acc _ => stepExpand acc) M5

def evalC (M : Array (Array Nat)) (ix iy iz : Nat) : Nat :=
  let mid := M.size / 2
  let t := M[mid]!
  let s := M[ix]![iy]! + M[ix]![iz]! + M[iy]![iz]! + 104 - t[ix]! - t[iy]! - t[iz]!
  (s % 23) + 1

def auditCube (maxM : Nat) : String := Id.run do
  let M := buildM maxM
  let n := M.size
  let mut counts := Array.replicate 24 0
  let mut totalSum := 0
  let mut dimers := 0
  let mut totalBonds := 0
  for ix in [:n] do
    for iy in [:n] do
      for iz in [:n] do
        let v := evalC M ix iy iz
        counts := counts.set! v (counts[v]! + 1)
        totalSum := totalSum + v
        if ix + 1 < n then
          totalBonds := totalBonds + 1
          if evalC M (ix + 1) iy iz == v then dimers := dimers + 1
        if iy + 1 < n then
          totalBonds := totalBonds + 1
          if evalC M ix (iy + 1) iz == v then dimers := dimers + 1
        if iz + 1 < n then
          totalBonds := totalBonds + 1
          if evalC M ix iy (iz + 1) == v then dimers := dimers + 1
  let minC := (counts.toList.drop 1).foldl Nat.min (n * n * n)
  let maxC := (counts.toList.drop 1).foldl Nat.max 0
  s!"C_{n} (D3d): V={n*n*n}, Soma={totalSum}, count(13)={counts[13]!}, " ++
  s!"min/max={minC}/{maxC}, Dimeros={dimers}/{totalBonds}"

def auditPerfect23 : String := Id.run do
  let mut counts := Array.replicate 23 0
  let mut dimers := 0
  let mut bonds := 0
  for x in [:23] do
    for y in [:23] do
      for z in [:23] do
        let v := (x + y + z + 13) % 23
        counts := counts.set! v (counts[v]! + 1)
        -- Verifica os 3 vizinhos com contorno periódico (3 * 23³ = 36.501 ligações)
        bonds := bonds + 3
        if ((x + 1) + y + z + 13) % 23 == v then dimers := dimers + 1
        if (x + (y + 1) + z + 13) % 23 == v then dimers := dimers + 1
        if (x + y + (z + 1) + 13) % 23 == v then dimers := dimers + 1
  let all529 := counts.all (· == 529)
  s!"C*_23 (100% Exato): V=12167, Todos_529={all529}, Dimeros_PBC={dimers}/{bonds}"

#eval auditCube 4       -- C_9  (729 células: Soma=8841, count(13)=49, min/max=6/72)
#eval auditCube 5       -- C_11 (1331 células: Soma=16411)
#eval auditPerfect23    -- C*_23 (12167 células: Todos_529=true, Dimeros_PBC=0/36501)

end SatorF23
