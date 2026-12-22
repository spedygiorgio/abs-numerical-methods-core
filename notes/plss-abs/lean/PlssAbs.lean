/-
  PlssAbs.lean -- machine-checked version of the identity "PLSS is a scaled ABS method".

  WHAT IS PROVED
  Over an arbitrary field K (so in particular over ℚ and ℝ, in exact arithmetic):
  the PLSS iteration with nested sketches and symmetric weight W produces the same iterates as
  the scaled ABS method with H₁ = W, vᵢ = sᵢ, zᵢ = wᵢ = Aᵀvᵢ, as long as the sketched Gram
  matrices Sₖᵀ A W Aᵀ Sₖ are nonsingular.

  The two iterations are defined INDEPENDENTLY, each from its own textbook formulas:
    * `absState`  : the ABS recursion (Abaffian update and step length), no Gram matrix;
    * `plss`      : the PLSS closed formula (Brust-Saunders), no Abaffian.
  The theorem `plss_eq_abs` says they coincide.

  WHAT A HUMAN STILL HAS TO CHECK
  Lean checks that the proof is correct.  It cannot check that the definitions below are a
  faithful transcription of the two methods: read sections 1 and 2 against the papers.

  Indices start at 0 here (they start at 1 in the note): `abs k` is the note's x_{k+1}^ABS,
  `plss k` is the note's x_k^PLSS.
-/
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Module

open Matrix

namespace PlssAbs

variable {K : Type*} [Field K] {m n : Type*} [Fintype m] [Fintype n]
variable (A : Matrix m n K) (b : m → K) (W : Matrix n n K) (x₀ : n → K)

/- σ is the sketch rule: it gives the column sₖ, which may depend on the step k and on the
   current iterate (e.g. the residual `b - A x`, a fixed random vector, a unit vector eᵢ,
   a column of A). -/
variable (σ : ℕ → (n → K) → (m → K))

/-! ### 1. The scaled ABS method with generalized Huang parameters

Parameters: H₁ = W,  vₖ = sₖ,  zₖ = wₖ = yₖ := Aᵀvₖ.  Written exactly as in the ABS papers,
with the ABS residual r = A x - b:
    sₖ = Hₖ Aᵀvₖ,   pₖ = Hₖᵀ zₖ,
    x_{k+1} = xₖ - (vₖᵀr / vₖᵀ A pₖ) pₖ,
    H_{k+1} = Hₖ - (Hₖ Aᵀvₖ)(wₖᵀ Hₖ) / (wₖᵀ Hₖ Aᵀvₖ).                                     -/

/-- One ABS step: from (xₖ, Hₖ) and vₖ to (x_{k+1}, H_{k+1}). -/
def absStep (x : n → K) (H : Matrix n n K) (v : m → K) : (n → K) × Matrix n n K :=
  let y := Aᵀ *ᵥ v                 -- Aᵀv
  let z := y                       -- Huang choice z = Aᵀv
  let w := y                       -- Huang choice w = Aᵀv
  let p := Hᵀ *ᵥ z                 -- search direction
  let r := A *ᵥ x - b              -- ABS residual
  (x - ((v ⬝ᵥ r) / (v ⬝ᵥ (A *ᵥ p))) • p,
   H - (w ⬝ᵥ (H *ᵥ y))⁻¹ • vecMulVec (H *ᵥ y) (w ᵥ* H))

/-- The ABS state (xₖ, Hₖ). -/
def absState : ℕ → (n → K) × Matrix n n K
  | 0 => (x₀, W)
  | k + 1 => absStep A b (absState k).1 (absState k).2 (σ k (absState k).1)

/-- The ABS iterate. -/
def abs (k : ℕ) : n → K := (absState A b W x₀ σ k).1

/-! ### 2. PLSS (Brust and Saunders)

    Sₖ = [s₁, ..., sₖ],   Yₖ = Aᵀ Sₖ,
    x_k = x_{k-1} + W Yₖ (Yₖᵀ W Yₖ)⁻¹ Sₖᵀ (b - A x_{k-1}).                                 -/

/-- Matrix whose columns are the given vectors. -/
def cols {ι : Type*} {k : ℕ} (f : Fin k → ι → K) : Matrix ι (Fin k) K :=
  Matrix.of fun i j => f j i

/-- One PLSS step with the whole sketch matrix S. -/
noncomputable def plssStep {k : ℕ} (S : Matrix m (Fin k) K) (x : n → K) : n → K :=
  let Y := Aᵀ * S
  x + (W * Y * (Yᵀ * W * Y)⁻¹) *ᵥ (Sᵀ *ᵥ (b - A *ᵥ x))

/-- The PLSS state after k steps: the iterate and the k sketch columns used so far. -/
noncomputable def plssState : (k : ℕ) → (n → K) × (Fin k → m → K)
  | 0 => (x₀, Fin.elim0)
  | k + 1 =>
    let x := (plssState k).1
    let S := Fin.snoc (α := fun _ => m → K) (plssState k).2 (σ k x)   -- S_{k+1} = [Sₖ, s]
    (plssStep A b W (cols S) x, S)

/-- The PLSS iterate. -/
noncomputable def plss (k : ℕ) : n → K := (plssState A b W x₀ σ k).1

/-- The sketched Gram matrix Sₖᵀ A W Aᵀ Sₖ of the PLSS run. -/
noncomputable def gram (k : ℕ) : Matrix (Fin k) (Fin k) K :=
  let Y := Aᵀ * cols (plssState A b W x₀ σ k).2
  Yᵀ * W * Y

/-! ### 3. Proof -/

/-- Multiplying a "snoc" matrix by a "snoc" vector. -/
lemma cols_snoc_mulVec {ι : Type*} {k : ℕ} (f : Fin k → ι → K) (a : ι → K)
    (c : Fin k → K) (t : K) :
    cols (Fin.snoc (α := fun _ => ι → K) f a) *ᵥ Fin.snoc (α := fun _ => K) c t
      = cols f *ᵥ c + t • a := by
  funext i
  simp only [mulVec, dotProduct, cols, of_apply, Fin.sum_univ_castSucc, Fin.snoc_castSucc,
    Fin.snoc_last, Pi.add_apply, Pi.smul_apply, smul_eq_mul]
  rw [mul_comm (a i) t]

/-- Column j of Aᵀ S, dotted with u, is (Sᵀ A u)ⱼ -style: the j-th entry of (AᵀS)ᵀu. -/
lemma transpose_mul_cols_mulVec {k : ℕ} (f : Fin k → m → K) (u : n → K) (j : Fin k) :
    ((Aᵀ * cols f)ᵀ *ᵥ u) j = (Aᵀ *ᵥ f j) ⬝ᵥ u := rfl

/-- Symmetry of a matrix lets us move it across the dot product. -/
lemma dot_mulVec_symm {H : Matrix n n K} (h : Hᵀ = H) (a c : n → K) :
    a ⬝ᵥ (H *ᵥ c) = (H *ᵥ a) ⬝ᵥ c := by
  rw [dotProduct_mulVec, ← mulVec_transpose, h]

/-- The properties of the k-th Abaffian that the proof needs. -/
structure Inv (k : ℕ) (H : Matrix n n K) (s : Fin k → m → K) : Prop where
  /-- H is symmetric -/
  symm : Hᵀ = H
  /-- H annihilates the previous yⱼ = Aᵀsⱼ -/
  kills : ∀ j, H *ᵥ (Aᵀ *ᵥ s j) = 0
  /-- H v differs from W v by a combination of the W yⱼ -/
  range : ∀ v, ∃ c : Fin k → K, H *ᵥ v = W *ᵥ (v - (Aᵀ * cols s) *ᵥ c)

/-- **Main theorem.**  As long as the Gram matrices are nonsingular, PLSS and scaled ABS
    generate the same iterates. -/
theorem plss_eq_abs [DecidableEq m] [DecidableEq n] (hW : Wᵀ = W) (N : ℕ)
    (hG : ∀ k ≤ N, IsUnit (gram A b W x₀ σ k).det) :
    ∀ k ≤ N, plss A b W x₀ σ k = abs A b W x₀ σ k := by
  -- Stronger induction statement: equal iterates, invariants of H, and Sₖᵀ(b - A xₖ) = 0.
  have key : ∀ k ≤ N,
      (plssState A b W x₀ σ k).1 = (absState A b W x₀ σ k).1 ∧
      Inv A W k (absState A b W x₀ σ k).2 (plssState A b W x₀ σ k).2 ∧
      ∀ j, (plssState A b W x₀ σ k).2 j ⬝ᵥ (b - A *ᵥ (plssState A b W x₀ σ k).1) = 0 := by
    intro k
    induction k with
    | zero =>
      intro _
      refine ⟨rfl, ⟨hW, fun j => j.elim0, fun v => ⟨Fin.elim0, ?_⟩⟩, fun j => j.elim0⟩
      have h0 : (Aᵀ * cols (plssState A b W x₀ σ 0).2) *ᵥ (Fin.elim0 : Fin 0 → K) = 0 := by
        funext i; simp [mulVec, dotProduct]
      rw [h0, sub_zero]; rfl
    | succ k ih =>
      intro hk
      obtain ⟨hx, hI, horth⟩ := ih (Nat.le_of_succ_le hk)
      -- names for the objects of step k
      set x := (plssState A b W x₀ σ k).1 with hxdef
      set f := (plssState A b W x₀ σ k).2 with hfdef
      set H := (absState A b W x₀ σ k).2 with hHdef
      set s := σ k x with hsdef
      set y := Aᵀ *ᵥ s with hydef
      set f' : Fin (k + 1) → m → K := Fin.snoc (α := fun _ => m → K) f s with hf'def
      set Y := Aᵀ * cols f' with hYdef
      set G := Yᵀ * W * Y with hGdef
      set δ := y ⬝ᵥ (H *ᵥ y) with hδdef
      set r := b - A *ᵥ x with hrdef
      have hGdet : IsUnit G.det := by
        have := hG (k + 1) hk
        exact this
      -- (1) H y = W Y c, where c = (-t, 1)
      obtain ⟨t, ht⟩ := hI.range y
      set c : Fin (k + 1) → K := Fin.snoc (α := fun _ => K) (-t) 1 with hcdef
      have hYc : Y *ᵥ c = y - (Aᵀ * cols f) *ᵥ t := by
        rw [hYdef, ← mulVec_mulVec, hf'def, hcdef, cols_snoc_mulVec, mulVec_add, mulVec_smul,
          one_smul, ← hydef, mulVec_neg, mulVec_neg, mulVec_mulVec]
        abel
      have hHy : H *ᵥ y = W *ᵥ (Y *ᵥ c) := by rw [hYc]; exact ht
      -- (2) G c = δ eₖ
      have hGc : G *ᵥ c = Pi.single (Fin.last k) δ := by
        have h1 : G *ᵥ c = Yᵀ *ᵥ (H *ᵥ y) := by
          rw [hGdef, ← mulVec_mulVec, ← mulVec_mulVec, ← hHy]
        rw [h1]
        funext j
        rw [hYdef, transpose_mul_cols_mulVec, dot_mulVec_symm hI.symm]
        induction j using Fin.lastCases with
        | last =>
          rw [Pi.single_eq_same, hf'def, Fin.snoc_last, ← hydef, ← dot_mulVec_symm hI.symm]
        | cast j =>
          rw [Pi.single_eq_of_ne (Fin.castSucc_lt_last j).ne, hf'def, Fin.snoc_castSucc,
            hI.kills j, zero_dotProduct]
      -- (3) δ ≠ 0, because G is nonsingular and c ≠ 0
      have hinv : ∀ u : Fin (k + 1) → K, G⁻¹ *ᵥ (G *ᵥ u) = u := by
        intro u; rw [mulVec_mulVec, nonsing_inv_mul G hGdet, one_mulVec]
      have hδ : δ ≠ 0 := by
        intro h0
        have hc0 : c = 0 := by
          have := hinv c
          rw [hGc, h0, Pi.single_zero, mulVec_zero] at this
          exact this.symm
        have h1 := congrFun hc0 (Fin.last k)
        rw [hcdef, Fin.snoc_last, Pi.zero_apply] at h1
        exact one_ne_zero h1
      -- (4) the PLSS step equals (ρ/δ) H y, with ρ = sᵀr
      set ρ := s ⬝ᵥ r with hρdef
      have hSr : (cols f')ᵀ *ᵥ r = Pi.single (Fin.last k) ρ := by
        funext j
        show f' j ⬝ᵥ r = _
        induction j using Fin.lastCases with
        | last => rw [Pi.single_eq_same, hf'def, Fin.snoc_last]
        | cast j =>
          rw [Pi.single_eq_of_ne (Fin.castSucc_lt_last j).ne, hf'def, Fin.snoc_castSucc]
          exact horth j
      have hsingle : Pi.single (Fin.last k) ρ = (ρ / δ) • (G *ᵥ c) := by
        rw [hGc, ← Pi.single_smul, smul_eq_mul, div_mul_cancel₀ ρ hδ]
      have hstep : plssStep A b W (cols f') x = x + (ρ / δ) • (H *ᵥ y) := by
        show x + (W * Y * G⁻¹) *ᵥ ((cols f')ᵀ *ᵥ r) = _
        rw [hSr, hsingle, mulVec_smul]
        congr 2
        rw [← mulVec_mulVec, hinv, ← mulVec_mulVec, ← hHy]
      -- (5) the ABS step is the same
      have hHt : Hᵀ *ᵥ y = H *ᵥ y := by rw [hI.symm]
      have hden : s ⬝ᵥ (A *ᵥ (H *ᵥ y)) = δ := by
        rw [dotProduct_mulVec, ← mulVec_transpose, ← hydef]
      have habsx : (absStep A b x H s).1 = x + (ρ / δ) • (H *ᵥ y) := by
        show x - ((s ⬝ᵥ (A *ᵥ x - b)) / (s ⬝ᵥ (A *ᵥ (Hᵀ *ᵥ y)))) • (Hᵀ *ᵥ y) = _
        rw [hHt, hden]
        have : s ⬝ᵥ (A *ᵥ x - b) = -ρ := by
          rw [hρdef, hrdef, ← dotProduct_neg, neg_sub]
        rw [this, neg_div, neg_smul, sub_neg_eq_add]
      have habsH : (absStep A b x H s).2 = H - δ⁻¹ • vecMulVec (H *ᵥ y) (H *ᵥ y) := by
        show H - (y ⬝ᵥ (H *ᵥ y))⁻¹ • vecMulVec (H *ᵥ y) (y ᵥ* H) = _
        rw [← mulVec_transpose, hHt]
      -- the states at step k+1
      have hP : plssState A b W x₀ σ (k + 1) = (plssStep A b W (cols f') x, f') := rfl
      have hA : absState A b W x₀ σ (k + 1) = absStep A b x H s := by
        show absStep A b (absState A b W x₀ σ k).1 H (σ k (absState A b W x₀ σ k).1) = _
        rw [← hx]
      -- action of the new Abaffian on a vector
      have hact : ∀ u, (H - δ⁻¹ • vecMulVec (H *ᵥ y) (H *ᵥ y)) *ᵥ u
          = H *ᵥ u - (δ⁻¹ * ((H *ᵥ y) ⬝ᵥ u)) • (H *ᵥ y) := by
        intro u
        rw [sub_mulVec, smul_mulVec, vecMulVec_mulVec, op_smul_eq_smul, smul_smul]
      refine ⟨?_, ?_, ?_⟩
      · rw [hP, hA, habsx]; exact hstep
      · rw [hP, hA, habsH]
        refine ⟨?_, ?_, ?_⟩
        · -- symmetry
          rw [transpose_sub, transpose_smul, transpose_vecMulVec, hI.symm]
        · -- annihilation of y₁ ... y_{k+1}
          intro j
          show (H - δ⁻¹ • vecMulVec (H *ᵥ y) (H *ᵥ y)) *ᵥ (Aᵀ *ᵥ f' j) = 0
          induction j using Fin.lastCases with
          | last =>
            rw [hf'def, Fin.snoc_last, ← hydef, hact]
            have : (H *ᵥ y) ⬝ᵥ y = δ := by rw [hδdef, dotProduct_comm]
            rw [this, inv_mul_cancel₀ hδ, one_smul, sub_self]
          | cast j =>
            rw [hf'def, Fin.snoc_castSucc, hact, hI.kills j]
            have : (H *ᵥ y) ⬝ᵥ (Aᵀ *ᵥ f j) = 0 := by
              rw [← dot_mulVec_symm hI.symm, hI.kills j, dotProduct_zero]
            rw [this, mul_zero, zero_smul, sub_zero]
        · -- range
          intro v
          obtain ⟨d, hd⟩ := hI.range v
          set μ := δ⁻¹ * ((H *ᵥ y) ⬝ᵥ v) with hμ
          refine ⟨Fin.snoc (α := fun _ => K) d 0 + μ • c, ?_⟩
          have hYd : Y *ᵥ Fin.snoc (α := fun _ => K) d 0 = (Aᵀ * cols f) *ᵥ d := by
            rw [hYdef, ← mulVec_mulVec, hf'def, cols_snoc_mulVec, zero_smul, add_zero,
              mulVec_mulVec]
          rw [hact, ← hμ, hd, hHy, ← mulVec_smul, ← mulVec_sub, mulVec_add, mulVec_smul, hYd]
          congr 1
          abel
      · -- the new residual is orthogonal to all sketch columns
        intro j
        rw [hP]
        show f' j ⬝ᵥ (b - A *ᵥ plssStep A b W (cols f') x) = 0
        have h0 : (cols f')ᵀ *ᵥ (b - A *ᵥ plssStep A b W (cols f') x) = 0 := by
          have hAp : (cols f')ᵀ *ᵥ (A *ᵥ (W *ᵥ (Y *ᵥ c))) = G *ᵥ c := by
            rw [mulVec_mulVec _ (cols f')ᵀ A]
            have : (cols f')ᵀ * A = Yᵀ := by
              rw [hYdef, transpose_mul, transpose_transpose]
            rw [this, hGdef]
            simp only [mulVec_mulVec, Matrix.mul_assoc]
          rw [hstep, mulVec_add, ← sub_sub, ← hrdef, mulVec_sub, mulVec_smul, mulVec_smul,
            hHy, hAp, ← hsingle, hSr, sub_self]
        exact congrFun h0 j
  intro k hk
  exact (key k hk).1

/-! ### 4. Sanity checks: the hypothesis of the theorem can be satisfied

A theorem whose hypothesis is never true would be empty.  Here A = I (2×2), W = I, and the
sketch columns are the unit vectors (PLSS-Kaczmarz): the Gram matrices are identities. -/

example : ∀ k ≤ 2, IsUnit (gram (1 : Matrix (Fin 2) (Fin 2) ℚ) ![3, 5] 1 0
    (fun k _ => if k = 0 then ![1, 0] else ![0, 1]) k).det := by
  intro k hk
  have h : gram (1 : Matrix (Fin 2) (Fin 2) ℚ) ![3, 5] 1 0
      (fun k _ => if k = 0 then ![1, 0] else ![0, 1]) k = 1 := by
    have hk' : k = 0 ∨ k = 1 ∨ k = 2 := by omega
    rcases hk' with rfl | rfl | rfl <;>
      ext i j <;> fin_cases i <;> fin_cases j <;>
      simp [gram, plssState, cols, Fin.snoc, Function.swap, Matrix.mul_apply,
        Fin.sum_univ_two]
  rw [h, det_one]
  exact isUnit_one

end PlssAbs

-- Lists the axioms the proof depends on.  Only Lean's three standard ones must appear
-- (propext, Classical.choice, Quot.sound); `sorryAx` would reveal an unfinished proof.
#print axioms PlssAbs.plss_eq_abs
