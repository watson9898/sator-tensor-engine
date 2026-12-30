/-
  OmniFpGeneral.lean — Provas Paramétricas Gerais sobre Qualquer Módulo Primo F_p (Lean 4 puro)
  Estende as verificações específicas de F_23 para qualquer p > 0 arbitrário:
  1. Teorema Geral da Obstrução de Paridade para QUALQUER cubo ímpar n³ = p · q com p ímpar
  2. Campo Geral de Korobov-Galois Φ_p(u, v, w) = (a0·u + a1·v + a2·w + s0) mod p:
     - Teorema de Uniformidade Exata (existência + unicidade em w) para QUALQUER p > 0 e a2 invertível mod p
     - Teorema Geral de Não-Colisão para deslocamentos (du, dv, dw) com ΔΦ ≢ 0 (mod p)
  3. Teorema Geral do Invariante Universal Σ_ciclo = s0 + p(p + 1) provado por indução para TODO p : Nat
-/

namespace OmniFpGeneral

-- ============================================================================
-- 1. TEOREMA GERAL DA OBSTRUÇÃO DE PARIDADE (Para TODO módulo p)
-- ============================================================================

theorem odd_cube_mod2 (n : Nat) (h : n % 2 = 1) : (n * n * n) % 2 = 1 := by
  simp [Nat.mul_mod, h]

/-- Para QUALQUER cubo ímpar n³ = p · q (com p ímpar arbitrário, não apenas 23),
    se um estado c ≠ C(0,0,0) possui contagem par (por inversão espacial D_3d),
    então count_c = q (uniformidade perfeita) é logicamente impossível (False). -/
theorem general_parity_obstruction (p n q count_c : Nat)
    (h_n_odd : n % 2 = 1)
    (h_vol : n * n * n = p * q)
    (h_even_orbit : count_c % 2 = 0)
    (h_uniform : count_c = q) : False := by
  have h1 : (n * n * n) % 2 = 1 := odd_cube_mod2 n h_n_odd
  rw [h_vol, ← h_uniform] at h1
  simp [Nat.mul_mod, h_even_orbit] at h1

-- ============================================================================
-- 2. CAMPO GERAL DE KOROBOV-GALOIS Φ_p PARA QUALQUER p > 0
-- ============================================================================

/-- Campo linear geral Φ_p(u, v, w) = (a0*u + a1*v + a2*w + s0) mod p em Fin p. -/
def phiP (p : Nat) (hp : 0 < p) (a0 a1 a2 s0 : Nat) (u v w : Fin p) : Fin p :=
  ⟨(a0 * u.val + a1 * v.val + a2 * w.val + s0) % p, Nat.mod_lt _ hp⟩

private theorem add_mod_sub_eq (p base s : Nat) (hb : base < p) (hs : s < p) :
    (base + (s + p - base)) % p = s := by
  have h1 : base + (s + p - base) = s + p := by omega
  rw [h1, Nat.add_mod_right, Nat.mod_eq_of_lt hs]

/-- Teorema Geral de Existência (Sobrejetividade em w):
    Para TODO p > 0 e TODO a2 com inversa multiplicativa inv (a2 * inv % p = 1 % p),
    dado qualquer (u, v) e alvo s ∈ Fin p, existe w ∈ Fin p tal que Φ_p(u, v, w) = s. -/
theorem phiP_exists_w (p : Nat) (hp : 0 < p) (a0 a1 a2 inv s0 : Nat)
    (h_inv : (a2 * inv) % p = 1 % p)
    (u v s : Fin p) :
    ∃ w : Fin p, phiP p hp a0 a1 a2 s0 u v w = s := by
  let rawBase := a0 * u.val + a1 * v.val + s0
  let base := rawBase % p
  have hbase : base < p := Nat.mod_lt _ hp
  let diff := s.val + p - base
  let w0 : Fin p := ⟨(diff * inv) % p, Nat.mod_lt _ hp⟩
  refine ⟨w0, ?_⟩
  apply Fin.ext
  dsimp [phiP, w0]
  have h_rearr : a0 * u.val + a1 * v.val + a2 * ((diff * inv) % p) + s0
      = rawBase + a2 * ((diff * inv) % p) := by
    dsimp [rawBase]; omega
  rw [h_rearr]
  have hmul_part : (a2 * ((diff * inv) % p)) % p = diff % p := by
    calc
      (a2 * ((diff * inv) % p)) % p
        = (a2 * (diff * inv)) % p := by
            rw [Nat.mul_mod a2 ((diff * inv) % p) p, Nat.mod_mod, ← Nat.mul_mod]
      _ = (diff * (a2 * inv)) % p := by
            have : a2 * (diff * inv) = diff * (a2 * inv) := by rw [Nat.mul_left_comm]
            rw [this]
      _ = (diff % p * ((a2 * inv) % p)) % p := by rw [Nat.mul_mod]
      _ = (diff % p * (1 % p)) % p := by rw [h_inv]
      _ = (diff * 1) % p := by rw [← Nat.mul_mod]
      _ = diff % p := by rw [Nat.mul_one]
  calc
    (rawBase + a2 * ((diff * inv) % p)) % p
      = (base + (a2 * ((diff * inv) % p)) % p) % p := by rw [Nat.add_mod]
    _ = (base + diff % p) % p := by rw [hmul_part]
    _ = (base % p + diff % p) % p := by rw [Nat.mod_eq_of_lt hbase]
    _ = (base + diff) % p := by rw [← Nat.add_mod]
    _ = s.val := add_mod_sub_eq p base s.val hbase s.isLt

/-- Teorema Geral de Unicidade (Injetividade em w):
    Se a2 é invertível mod p (a2 * inv ≡ 1 mod p), então Φ_p(u, v, w1) = Φ_p(u, v, w2) → w1 = w2.
    Combinado com phiP_exists_w, prova uniformidade exata de 100% em p³ para QUALQUER p primo. -/
theorem phiP_unique_w (p : Nat) (hp : 0 < p) (a0 a1 a2 inv s0 : Nat)
    (h_inv : (a2 * inv) % p = 1 % p)
    (u v w1 w2 : Fin p)
    (heq : phiP p hp a0 a1 a2 s0 u v w1 = phiP p hp a0 a1 a2 s0 u v w2) :
    w1 = w2 := by
  have hval := congrArg Fin.val heq
  dsimp [phiP] at hval
  let base := a0 * u.val + a1 * v.val + s0
  have hsum : (base + a2 * w1.val) % p = (base + a2 * w2.val) % p := by
    have r1 : a0 * u.val + a1 * v.val + a2 * w1.val + s0 = base + a2 * w1.val := by omega
    have r2 : a0 * u.val + a1 * v.val + a2 * w2.val + s0 = base + a2 * w2.val := by omega
    rw [← r1, ← r2]; exact hval
  have hcancel : (a2 * w1.val) % p = (a2 * w2.val) % p := by
    let comp := p - base % p
    have hcomp : (comp + base) % p = 0 := by
      have hb : base % p < p := Nat.mod_lt _ hp
      rw [Nat.add_mod]
      have hsum_mod : (comp % p + base % p) % p = (comp + base % p) % p := by
        rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
      rw [hsum_mod]
      have hcp : comp + base % p = p := by dsimp [comp]; omega
      rw [hcp, Nat.mod_self]
    have hstep : (comp + (base + a2 * w1.val)) % p = (comp + (base + a2 * w2.val)) % p := by
      rw [Nat.add_mod comp (base + a2 * w1.val) p, hsum, ← Nat.add_mod]
    have hl : (comp + (base + a2 * w1.val)) % p = (a2 * w1.val) % p := by
      rw [← Nat.add_assoc, Nat.add_mod, hcomp, Nat.zero_add, Nat.mod_mod]
    have hr : (comp + (base + a2 * w2.val)) % p = (a2 * w2.val) % p := by
      rw [← Nat.add_assoc, Nat.add_mod, hcomp, Nat.zero_add, Nat.mod_mod]
    rw [← hl, ← hr]; exact hstep
  have hmul : (inv * (a2 * w1.val)) % p = (inv * (a2 * w2.val)) % p := by
    rw [Nat.mul_mod inv (a2 * w1.val) p, hcancel, ← Nat.mul_mod]
  have hsimp : ∀ w : Fin p, (inv * (a2 * w.val)) % p = w.val := by
    intro w
    calc
      (inv * (a2 * w.val)) % p
        = ((a2 * inv) * w.val) % p := by
            have : inv * (a2 * w.val) = (a2 * inv) * w.val := by
              rw [← Nat.mul_assoc, Nat.mul_comm inv a2]
            rw [this]
      _ = (((a2 * inv) % p) * (w.val % p)) % p := by rw [Nat.mul_mod]
      _ = ((1 % p) * (w.val % p)) % p := by rw [h_inv]
      _ = (1 * w.val) % p := by rw [← Nat.mul_mod]
      _ = w.val % p := by rw [Nat.one_mul]
      _ = w.val := Nat.mod_eq_of_lt w.isLt
  apply Fin.ext
  rw [← hsimp w1, ← hsimp w2]
  exact hmul

/-- Teorema Geral de Não-Colisão em Redes Cristalinas para QUALQUER módulo inteiro p:
    Se ΔΦ = (a0*du + a1*dv + a2*dw) mod p ≠ 0, então vizinhos nunca compartilham estado. -/
def phiIntP (p a0 a1 a2 s0 u v w : Int) : Int :=
  (a0 * u + a1 * v + a2 * w + s0) % p

theorem phiIntP_shift_ne (p a0 a1 a2 s0 u v w du dv dw : Int)
    (h_ne : (a0 * du + a1 * dv + a2 * dw) % p ≠ 0) :
    phiIntP p a0 a1 a2 s0 (u + du) (v + dv) (w + dw) ≠ phiIntP p a0 a1 a2 s0 u v w := by
  intro heq
  dsimp [phiIntP] at heq
  have h1 : a0 * (u + du) + a1 * (v + dv) + a2 * (w + dw) + s0
      = (a0 * u + a1 * v + a2 * w + s0) + (a0 * du + a1 * dv + a2 * dw) := by
    have ha : a0 * (u + du) = a0 * u + a0 * du := Int.mul_add a0 u du
    have hb : a1 * (v + dv) = a1 * v + a1 * dv := Int.mul_add a1 v dv
    have hc : a2 * (w + dw) = a2 * w + a2 * dw := Int.mul_add a2 w dw
    omega
  rw [h1] at heq
  let base := a0 * u + a1 * v + a2 * w + s0
  let delta := a0 * du + a1 * dv + a2 * dw
  have h2 : (base + delta) % p = base % p := heq
  have hsub : ((base + delta) - base) % p = 0 := by
    rw [Int.sub_emod, h2, Int.sub_self, Int.zero_emod]
  have hsimp : (base + delta) - base = delta := by omega
  rw [hsimp] at hsub
  exact h_ne hsub

-- ============================================================================
-- 3. TEOREMA GERAL DO INVARIANTE UNIVERSAL Σ_ciclo = s0 + p(p + 1) PARA TODO p
-- ============================================================================

def sumOneTo : Nat → Nat
  | 0 => 0
  | n + 1 => sumOneTo n + (n + 1)

/-- Identidade de Gauss: 2 * ∑_{k=1}^p k = p * (p + 1), provada por indução para TODO p : Nat. -/
theorem two_mul_sumOneTo (p : Nat) : 2 * sumOneTo p = p * (p + 1) := by
  induction p with
  | zero => rfl
  | succ k ih =>
    dsimp [sumOneTo]
    have hstep : 2 * (sumOneTo k + (k + 1)) = 2 * sumOneTo k + 2 * (k + 1) := by omega
    rw [hstep, ih]
    have hmul : k * (k + 1) + 2 * (k + 1) = (k + 2) * (k + 1) := by
      rw [← Nat.add_mul]
    rw [hmul, Nat.mul_comm]

/-- Invariante Universal para QUALQUER corpo primo F_p (e qualquer centro s0):
    Σ_ciclo(p) = s0 + p * (p + 1). -/
theorem universal_cycle_invariant_formula (p s0 : Nat) :
    s0 + 2 * sumOneTo p = s0 + p * (p + 1) := by
  rw [two_mul_sumOneTo p]

-- Verificações concretas instantâneas usando o teorema fechado (sem recursão profunda!)
theorem check_inv_23   : 13 + 2 * sumOneTo 23   = 565 := by
  rw [universal_cycle_invariant_formula]

theorem check_inv_101  : 13 + 2 * sumOneTo 101  = 10315 := by
  rw [universal_cycle_invariant_formula]

theorem check_inv_503  : 13 + 2 * sumOneTo 503  = 253525 := by
  rw [universal_cycle_invariant_formula]

theorem check_inv_1009 : 13 + 2 * sumOneTo 1009 = 1019103 := by
  rw [universal_cycle_invariant_formula]

-- Instâncias paramétricas de invertibilidade de a2 para F_23, F_233 (Plastic ρ_3) e F_1009
theorem check_inv_a2_23   : (9 * 18) % 23 = 1 % 23 := by decide
theorem check_inv_a2_233  : (133 * 226) % 233 = 1 % 233 := by decide
theorem check_inv_a2_1009 : (100 * 111) % 1009 = 1 % 1009 := by decide

end OmniFpGeneral
