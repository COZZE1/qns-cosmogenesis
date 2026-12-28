/-
  Cosmogenesis Paper 13 (C-12 V1 — Phase 12) Formal Verification Kernel
  Zero-import pure-Init Lean 4.37.1 (0 imports, 0 Mathlib, 0 sorryAx, 0 Lean.ofReduceBool)
  Author: Nanjie Ma (ORCID: 0009-0002-4415-1209, Quantum Narrative School / QNS)
  Date: 2026-12-27

  32 Public Theorems:
    Part 1 (1..8)  : Pure-Order Scale-Covariant Sub-Diamond Gate (SCOV_LOC_G35)
    Part 2 (9..20) : Mirror #14 Exact Discrete Causal-Set Green-Stokes / Cauchy-Cut
                     Symplectic Flux Conservation & Global Klein-Gordon Noether Identity
    Part 3 (21..28): Two-Source 4-Region Causal Partition, Retarded Linearity, Dipole
                     Cancellation, Beyond-Halo Stratification & Incoming-Null Shear Q2
    Part 4 (29..32): Open Alexandrov Sub-Diamonds, Volume Scaling & Standard-B Refinement
-/

namespace C12Kernel

-- ============================================================================
-- Helper arithmetic & finite sum engine over Int (pure Init)
-- ============================================================================

def sumRange : Nat → (Nat → Int) → Int
  | 0, _ => 0
  | n + 1, f => sumRange n f + f n

def sumSub (a len : Nat) (f : Nat → Int) : Int :=
  sumRange len (fun i => f (a + i))

private theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  cases x with
  | ofNat n => exact Int.natCast_nonneg (n * n)
  | negSucc n =>
    have h : Int.negSucc n * Int.negSucc n = Int.ofNat ((n + 1) * (n + 1)) := by
      change (-(Int.ofNat (n + 1))) * (-(Int.ofNat (n + 1))) = Int.ofNat ((n + 1) * (n + 1))
      rw [Int.neg_mul_neg]
      rfl
    rw [h]
    exact Int.natCast_nonneg _

private theorem sumRange_nonneg (n : Nat) (f : Nat → Int) (hf : ∀ i, i < n → 0 ≤ f i) :
    0 ≤ sumRange n f := by
  induction n with
  | zero => exact Int.le_refl 0
  | succ k ih =>
    simp only [sumRange]
    have h1 := ih (fun i hi => hf i (Nat.lt_succ_of_lt hi))
    have h2 := hf k (Nat.lt_succ_self k)
    omega

-- ============================================================================
-- PART 1: Pure-Order Scale-Covariant Sub-Diamond Gate SCOV_LOC_G35 (Theorems 1..8)
-- ============================================================================

def clampNat (x lo hi : Nat) : Nat :=
  if x < lo then lo else if x > hi then hi else x

def scovLo (vbar loCap : Nat) : Nat := clampNat (vbar / 4) 12 loCap
def scovHi (vbar hiCap : Nat) : Nat := clampNat vbar 64 hiCap
def scovHiEff (vbar loCap hiCap : Nat) : Nat :=
  let lo := scovLo vbar loCap
  let hi := scovHi vbar hiCap
  if hi < lo + 16 then lo + 16 else hi

-- Theorem 1
theorem scov_lo_bounds (vbar loCap : Nat) (hcap : 12 ≤ loCap) :
    12 ≤ scovLo vbar loCap ∧ scovLo vbar loCap ≤ loCap := by
  unfold scovLo clampNat
  split
  · omega
  · split <;> omega

-- Theorem 2
theorem scov_hi_bounds (vbar hiCap : Nat) (hcap : 64 ≤ hiCap) :
    64 ≤ scovHi vbar hiCap ∧ scovHi vbar hiCap ≤ hiCap := by
  unfold scovHi clampNat
  split
  · omega
  · split <;> omega

-- Theorem 3: For small intrinsic past volume vbar <= 48, SCOV reduces identically to [12, 64]
theorem scov_small_vbar_reduces_to_fixed_12_64
    (vbar loCap hiCap : Nat) (hv : vbar ≤ 48) (hlo : 12 ≤ loCap) (_hhi : 64 ≤ hiCap) :
    scovLo vbar loCap = 12 ∧ scovHi vbar hiCap = 64 := by
  unfold scovLo scovHi clampNat
  constructor
  · split
    · rfl
    · split <;> omega
  · split
    · rfl
    · split <;> omega

-- Theorem 4: Monotonicity of scale-covariant window in intrinsic past volume vbar
theorem scov_window_monotone_in_vbar
    (v1 v2 loCap hiCap : Nat) (hv : v1 ≤ v2) (hlo : 12 ≤ loCap) (hhi : 64 ≤ hiCap) :
    scovLo v1 loCap ≤ scovLo v2 loCap ∧ scovHi v1 hiCap ≤ scovHi v2 hiCap := by
  unfold scovLo scovHi clampNat
  have hd : v1 / 4 ≤ v2 / 4 := Nat.div_le_div_right hv
  constructor
  · split <;> split <;> (try split) <;> (try split) <;> omega
  · split <;> split <;> (try split) <;> (try split) <;> omega

-- Theorem 5: Guaranteed non-empty mesoscale bandwidth mHiEff >= mLo + 16
theorem scov_window_nonempty_gap (vbar loCap hiCap : Nat) :
    scovLo vbar loCap + 16 ≤ scovHiEff vbar loCap hiCap := by
  unfold scovHiEff
  dsimp only
  split <;> omega

def emaScaled (S a dOld dNow : Int) : Int := (S - a) * dOld + a * dNow

-- Theorem 6: Convex-combination invariance of EMA under [L, U]
theorem ema_convex_bounds_c12 (S a L U dOld dNow : Int)
    (ha0 : 0 ≤ a) (haS : a ≤ S) (h1 : L ≤ dOld) (h2 : dOld ≤ U) (h3 : L ≤ dNow) (h4 : dNow ≤ U) :
    S * L ≤ emaScaled S a dOld dNow ∧ emaScaled S a dOld dNow ≤ S * U := by
  unfold emaScaled
  have hsa : 0 ≤ S - a := by omega
  have hl1 : (S - a) * L ≤ (S - a) * dOld := Int.mul_le_mul_of_nonneg_left h1 hsa
  have hl2 : a * L ≤ a * dNow := Int.mul_le_mul_of_nonneg_left h3 ha0
  have hu1 : (S - a) * dOld ≤ (S - a) * U := Int.mul_le_mul_of_nonneg_left h2 hsa
  have hu2 : a * dNow ≤ a * U := Int.mul_le_mul_of_nonneg_left h4 ha0
  have hSL : S * L = (S - a) * L + a * L := by rw [Int.sub_mul]; omega
  have hSU : S * U = (S - a) * U + a * U := by rw [Int.sub_mul]; omega
  constructor <;> omega

def smoothstepScaled (W x : Int) : Int :=
  if x ≤ 0 then 0
  else if W ≤ x then W * W * W
  else x * x * (3 * W - 2 * x)

-- Theorem 7: Exact 4D inertness lock when d_loc >= d0 + w
theorem loc_gate_inert_above_threshold_c12 (d0 w dLoc : Int) (hw : 0 < w) (hd : d0 + w ≤ dLoc) :
    smoothstepScaled w (dLoc - d0) = w * w * w := by
  unfold smoothstepScaled
  split
  · omega
  · split
    · rfl
    · omega

-- Theorem 8: Exact UV silence (gate = 0) when d_loc <= d0
theorem loc_gate_off_below_threshold_c12 (d0 w dLoc : Int) (hd : dLoc ≤ d0) :
    smoothstepScaled w (dLoc - d0) = 0 := by
  unfold smoothstepScaled
  split
  · rfl
  · omega

-- ============================================================================
-- PART 2: Mirror #14 Exact Discrete Causal-Set Green-Stokes / Cauchy-Cut
--         Symplectic Flux Conservation & Global Klein-Gordon Noether Law
--         (Theorems 9..20)
-- ============================================================================

-- Theorem 9
theorem sumRange_add (n : Nat) (f g : Nat → Int) :
    sumRange n (fun i => f i + g i) = sumRange n f + sumRange n g := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [sumRange, ih]
    omega

-- Theorem 10
theorem sumRange_sub (n : Nat) (f g : Nat → Int) :
    sumRange n (fun i => f i - g i) = sumRange n f - sumRange n g := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [sumRange, ih]
    omega

-- Theorem 11
theorem sumRange_zero (n : Nat) (f : Nat → Int) (hf : ∀ i, i < n → f i = 0) :
    sumRange n f = 0 := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [sumRange]
    have h1 : sumRange k f = 0 := ih (fun i hi => hf i (Nat.lt_succ_of_lt hi))
    have h2 : f k = 0 := hf k (Nat.lt_succ_self k)
    omega

private theorem sumRange_congr (n : Nat) (f g : Nat → Int) (h : ∀ i, i < n → f i = g i) :
    sumRange n f = sumRange n g := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [sumRange]
    rw [ih (fun i hi => h i (Nat.lt_succ_of_lt hi)), h k (Nat.lt_succ_self k)]

private theorem sumRange_mul_left (n : Nat) (c : Int) (f : Nat → Int) :
    sumRange n (fun i => c * f i) = c * sumRange n f := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    simp only [sumRange, ih, Int.mul_add]

private theorem sumRange_const (n : Nat) (c : Int) :
    sumRange n (fun _ => c) = Int.ofNat n * c := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    simp only [sumRange, ih]
    have h : Int.ofNat (k + 1) = Int.ofNat k + 1 := rfl
    rw [h, Int.add_mul, Int.one_mul]

-- Theorem 12: Exact causal cut split sumRange (a + b) = past [0..a) + future [a..a+b)
theorem sumRange_split (a b : Nat) (f : Nat → Int) :
    sumRange (a + b) f = sumRange a f + sumSub a b f := by
  unfold sumSub
  induction b with
  | zero => simp [sumRange]
  | succ m ih =>
    have hadd : a + (m + 1) = (a + m) + 1 := by omega
    rw [hadd]
    simp only [sumRange, ih]
    omega

private theorem sumRange_split_le (k N : Nat) (hk : k ≤ N) (f : Nat → Int) :
    sumRange N f = sumRange k f + sumSub k (N - k) f := by
  have hN : N = k + (N - k) := by omega
  conv => lhs; rw [hN]
  exact sumRange_split k (N - k) f

-- Theorem 13: Exact double-sum Fubini swap on arbitrary finite rectangular domains
theorem sumRange_double_swap (m n : Nat) (F : Nat → Nat → Int) :
    sumRange m (fun i => sumRange n (fun j => F i j)) =
    sumRange n (fun j => sumRange m (fun i => F i j)) := by
  induction m with
  | zero =>
    simp only [sumRange]
    exact (sumRange_zero n (fun _ => 0) (fun _ _ => rfl)).symm
  | succ k ih =>
    simp only [sumRange, ih]
    rw [← sumRange_add]

def bdRetOp (N : Nat) (c4 : Int) (b : Nat → Nat → Int) (phi : Nat → Int) (x : Nat) : Int :=
  -(c4 * phi x) + sumRange N (fun y => b x y * phi y)

def bdAdvOp (N : Nat) (c4 : Int) (b : Nat → Nat → Int) (psi : Nat → Int) (x : Nat) : Int :=
  -(c4 * psi x) + sumRange N (fun z => b z x * psi z)

def cauchyFlux (N k : Nat) (b : Nat → Nat → Int) (phi psi : Nat → Int) : Int :=
  sumRange k (fun x => sumSub k (N - k) (fun z => b z x * phi x * psi z))

def greenStokesVol (N k : Nat) (c4 : Int) (b : Nat → Nat → Int) (phi psi : Nat → Int) : Int :=
  sumRange k (fun x => phi x * bdAdvOp N c4 b psi x - psi x * bdRetOp N c4 b phi x)

-- Theorem 14: EXACT DISCRETE CAUSAL-SET GREEN-STOKES THEOREM
theorem retarded_green_stokes_exact_identity
    (N k : Nat) (hk : k ≤ N) (c4 : Int) (b : Nat → Nat → Int)
    (hcausal : ∀ x y, x ≤ y → b x y = 0)
    (phi psi : Nat → Int) :
    greenStokesVol N k c4 b phi psi = cauchyFlux N k b phi psi := by
  unfold greenStokesVol cauchyFlux bdAdvOp bdRetOp
  have hpt : ∀ x, x < k →
      phi x * (-(c4 * psi x) + sumRange N (fun z => b z x * psi z)) -
      psi x * (-(c4 * phi x) + sumRange N (fun y => b x y * phi y)) =
      sumRange N (fun z => b z x * phi x * psi z) -
      sumRange N (fun y => b x y * psi x * phi y) := by
    intro x _
    rw [Int.mul_add, Int.mul_add, Int.mul_neg, Int.mul_neg]
    have hdiag : phi x * (c4 * psi x) = psi x * (c4 * phi x) := by
      rw [← Int.mul_assoc, Int.mul_comm (phi x) c4, Int.mul_assoc, Int.mul_comm (phi x) (psi x),
          ← Int.mul_assoc, Int.mul_comm c4 (psi x), Int.mul_assoc]
    have hs1 : phi x * sumRange N (fun z => b z x * psi z) =
               sumRange N (fun z => b z x * phi x * psi z) := by
      rw [← sumRange_mul_left]
      apply sumRange_congr
      intro z _
      rw [← Int.mul_assoc, Int.mul_comm (phi x) (b z x)]
    have hs2 : psi x * sumRange N (fun y => b x y * phi y) =
               sumRange N (fun y => b x y * psi x * phi y) := by
      rw [← sumRange_mul_left]
      apply sumRange_congr
      intro y _
      rw [← Int.mul_assoc, Int.mul_comm (psi x) (b x y)]
    rw [hs1, hs2]
    omega
  rw [sumRange_congr k _ _ hpt, sumRange_sub]
  have hret_tail_zero : ∀ x, x < k →
      sumRange N (fun y => b x y * psi x * phi y) =
      sumRange k (fun y => b x y * psi x * phi y) := by
    intro x hx
    rw [sumRange_split_le k N hk]
    have hz : sumSub k (N - k) (fun y => b x y * psi x * phi y) = 0 := by
      unfold sumSub
      apply sumRange_zero
      intro i _
      dsimp only
      have hxy : x ≤ k + i := by omega
      rw [hcausal x (k + i) hxy]
      simp
    omega
  have hadv_split : ∀ x, x < k →
      sumRange N (fun z => b z x * phi x * psi z) =
      sumRange k (fun z => b z x * phi x * psi z) +
      sumSub k (N - k) (fun z => b z x * phi x * psi z) := by
    intro x _
    exact sumRange_split_le k N hk (fun z => b z x * phi x * psi z)
  rw [sumRange_congr k _ _ hadv_split, sumRange_congr k _ _ hret_tail_zero, sumRange_add]
  have hswap :
      sumRange k (fun x => sumRange k (fun z => b z x * phi x * psi z)) =
      sumRange k (fun x => sumRange k (fun y => b x y * psi x * phi y)) := by
    rw [sumRange_double_swap k k (fun x z => b z x * phi x * psi z)]
    apply sumRange_congr
    intro z _
    apply sumRange_congr
    intro x _
    rw [Int.mul_assoc (b z x), Int.mul_comm (phi x) (psi z), ← Int.mul_assoc]
  rw [hswap]
  omega

-- Theorem 15: EXACT SOURCE-FREE CAUCHY-CUT SYMPLECTIC FLUX INVARIANCE
theorem cauchy_cut_symplectic_flux_invariance
    (N k1 k2 : Nat) (hk12 : k1 ≤ k2) (hk2N : k2 ≤ N) (c4 : Int) (b : Nat → Nat → Int)
    (hcausal : ∀ x y, x ≤ y → b x y = 0)
    (phi psi : Nat → Int)
    (hsrc_free : ∀ x, k1 ≤ x → x < k2 → bdRetOp N c4 b phi x = 0)
    (hdet_free : ∀ x, k1 ≤ x → x < k2 → bdAdvOp N c4 b psi x = 0) :
    cauchyFlux N k2 b phi psi = cauchyFlux N k1 b phi psi := by
  have h1 := retarded_green_stokes_exact_identity N k1 (Nat.le_trans hk12 hk2N) c4 b hcausal phi psi
  have h2 := retarded_green_stokes_exact_identity N k2 hk2N c4 b hcausal phi psi
  rw [← h1, ← h2]
  unfold greenStokesVol
  rw [sumRange_split_le k1 k2 hk12]
  have hz : sumSub k1 (k2 - k1) (fun x => phi x * bdAdvOp N c4 b psi x - psi x * bdRetOp N c4 b phi x) = 0 := by
    unfold sumSub
    apply sumRange_zero
    intro i hi
    dsimp only
    rw [hsrc_free (k1 + i) (by omega) (by omega), hdet_free (k1 + i) (by omega) (by omega)]
    simp
  omega

-- Theorem 16: EXACT GLOBAL RETARDED-ADVANCED RECIPROCITY
theorem global_retarded_advanced_reciprocity
    (N : Nat) (c4 : Int) (b : Nat → Nat → Int)
    (hcausal : ∀ x y, x ≤ y → b x y = 0)
    (phi psi : Nat → Int) :
    sumRange N (fun x => phi x * bdAdvOp N c4 b psi x) =
    sumRange N (fun x => psi x * bdRetOp N c4 b phi x) := by
  have h := retarded_green_stokes_exact_identity N N (Nat.le_refl N) c4 b hcausal phi psi
  unfold greenStokesVol cauchyFlux at h
  have hflux0 : sumRange N (fun x => sumSub N (N - N) (fun z => b z x * phi x * psi z)) = 0 := by
    apply sumRange_zero
    intro _ _
    have h0 : N - N = 0 := Nat.sub_self N
    rw [h0]; rfl
  rw [hflux0, sumRange_sub] at h
  omega

-- Theorem 17: Exact Source-Detector Charge Conservation across any separating Cauchy cut P_k
theorem source_detector_charge_conservation
    (N k : Nat) (hk : k ≤ N) (c4 : Int) (b : Nat → Nat → Int)
    (hcausal : ∀ x y, x ≤ y → b x y = 0)
    (phi psi : Nat → Int)
    (hsrc_past : ∀ x, k ≤ x → x < N → bdRetOp N c4 b phi x = 0)
    (hdet_fut  : ∀ x, x < k → bdAdvOp N c4 b psi x = 0) :
    cauchyFlux N k b phi psi = -(sumRange k (fun x => psi x * bdRetOp N c4 b phi x)) ∧
    cauchyFlux N k b phi psi = -(sumSub k (N - k) (fun z => phi z * bdAdvOp N c4 b psi z)) := by
  have hgs := retarded_green_stokes_exact_identity N k hk c4 b hcausal phi psi
  have hpart1 : greenStokesVol N k c4 b phi psi = -(sumRange k (fun x => psi x * bdRetOp N c4 b phi x)) := by
    unfold greenStokesVol
    rw [sumRange_sub]
    have hz : sumRange k (fun x => phi x * bdAdvOp N c4 b psi x) = 0 := by
      apply sumRange_zero
      intro x hx
      rw [hdet_fut x hx]; simp
    omega
  have hrec := global_retarded_advanced_reciprocity N c4 b hcausal phi psi
  rw [sumRange_split_le k N hk (fun x => phi x * bdAdvOp N c4 b psi x),
      sumRange_split_le k N hk (fun x => psi x * bdRetOp N c4 b phi x)] at hrec
  have hz1 : sumRange k (fun x => phi x * bdAdvOp N c4 b psi x) = 0 := by
    apply sumRange_zero
    intro x hx
    rw [hdet_fut x hx]; simp
  have hz2 : sumSub k (N - k) (fun x => psi x * bdRetOp N c4 b phi x) = 0 := by
    unfold sumSub
    apply sumRange_zero
    intro i hi
    dsimp only
    rw [hsrc_past (k + i) (by omega) (by omega)]; simp
  constructor <;> omega

-- Theorem 18: Exact Global Conservation of ANY Antisymmetric Discrete Current
theorem antisym_global_divergence_zero
    (N : Nat) (j : Nat → Nat → Int) (hanti : ∀ x y, j x y + j y x = 0) :
    sumRange N (fun x => sumRange N (fun y => j x y)) = 0 := by
  have hswap := sumRange_double_swap N N j
  have hsum :
      sumRange N (fun x => sumRange N (fun y => j x y)) +
      sumRange N (fun x => sumRange N (fun y => j y x)) = 0 := by
    rw [← sumRange_add]
    apply sumRange_zero
    intro x _
    rw [← sumRange_add]
    apply sumRange_zero
    intro y _
    exact hanti x y
  omega

def bdSymOp (N : Nat) (c4 : Int) (w : Nat → Nat → Int) (phi : Nat → Int) (x : Nat) : Int :=
  -(c4 * phi x) + sumRange N (fun y => w x y * phi y)

def noetherCurr (w : Nat → Nat → Int) (f g : Nat → Int) (x y : Nat) : Int :=
  w x y * (f y * g x - g y * f x)

-- Theorem 19: Exact Discrete Klein-Gordon Noether Divergence Identity (diagonal -c4 cancels identically)
theorem symmetric_bd_noether_divergence_identity
    (N : Nat) (c4 : Int) (w : Nat → Nat → Int) (f g : Nat → Int) (x : Nat) :
    sumRange N (fun y => noetherCurr w f g x y) =
    g x * bdSymOp N c4 w f x - f x * bdSymOp N c4 w g x := by
  unfold noetherCurr bdSymOp
  rw [Int.mul_add, Int.mul_add, Int.mul_neg, Int.mul_neg]
  have hdiag : g x * (c4 * f x) = f x * (c4 * g x) := by
    rw [← Int.mul_assoc, Int.mul_comm (g x) c4, Int.mul_assoc, Int.mul_comm (g x) (f x),
        ← Int.mul_assoc, Int.mul_comm c4 (f x), Int.mul_assoc]
  have hs1 : g x * sumRange N (fun y => w x y * f y) =
             sumRange N (fun y => w x y * (f y * g x)) := by
    rw [← sumRange_mul_left]
    apply sumRange_congr
    intro y _
    rw [← Int.mul_assoc, Int.mul_comm (g x) (w x y), Int.mul_assoc, Int.mul_comm (g x) (f y)]
  have hs2 : f x * sumRange N (fun y => w x y * g y) =
             sumRange N (fun y => w x y * (g y * f x)) := by
    rw [← sumRange_mul_left]
    apply sumRange_congr
    intro y _
    rw [← Int.mul_assoc, Int.mul_comm (f x) (w x y), Int.mul_assoc, Int.mul_comm (f x) (g y)]
  have hsub : sumRange N (fun y => w x y * (f y * g x - g y * f x)) =
              sumRange N (fun y => w x y * (f y * g x)) -
              sumRange N (fun y => w x y * (g y * f x)) := by
    rw [← sumRange_sub]
    apply sumRange_congr
    intro y _
    exact Int.mul_sub (w x y) (f y * g x) (g y * f x)
  rw [hs1, hs2, hsub]
  omega

-- Theorem 20: Exact Off-Source Local Conservation (mass term -m^2 cancels identically too!)
theorem symmetric_bd_noether_off_source_zero
    (N : Nat) (c4 m2 : Int) (w : Nat → Nat → Int) (f g : Nat → Int) (x : Nat)
    (hf : bdSymOp N c4 w f x = m2 * f x)
    (hg : bdSymOp N c4 w g x = m2 * g x) :
    sumRange N (fun y => noetherCurr w f g x y) = 0 := by
  rw [symmetric_bd_noether_divergence_identity N c4 w f g x, hf, hg]
  have hm : g x * (m2 * f x) = f x * (m2 * g x) := by
    rw [← Int.mul_assoc, Int.mul_comm (g x) m2, Int.mul_assoc, Int.mul_comm (g x) (f x),
        ← Int.mul_assoc, Int.mul_comm m2 (f x), Int.mul_assoc]
  omega

-- ============================================================================
-- PART 3: Two-Source Causal Partition, Retarded Linearity, Dipole Cancellation,
--         Beyond-Halo Stratification & Incoming-Null Shear Q2 (Theorems 21..28)
-- ============================================================================

def indBool (b : Bool) : Int := if b then 1 else 0

-- Theorem 21: Exact disjoint 4-way causal partition of every element into R1, R2, R12, Rout
theorem two_source_four_region_disjoint_partition (in1 in2 : Bool) :
    indBool (in1 && !in2) + indBool (!in1 && in2) + indBool (in1 && in2) + indBool (!in1 && !in2) = 1 := by
  cases in1 <;> cases in2 <;> rfl

-- Theorem 22: Exact count conservation |R1| + |R2| + |R12| + |Rout| = M over any post-seed domain
theorem two_source_four_region_count_conservation (M : Nat) (in1 in2 : Nat → Bool) :
    sumRange M (fun y => indBool (in1 y && !in2 y)) +
    sumRange M (fun y => indBool (!in1 y && in2 y)) +
    sumRange M (fun y => indBool (in1 y && in2 y)) +
    sumRange M (fun y => indBool (!in1 y && !in2 y)) = Int.ofNat M := by
  induction M with
  | zero => rfl
  | succ k ih =>
    simp only [sumRange]
    have h1 := two_source_four_region_disjoint_partition (in1 k) (in2 k)
    have hsucc : Int.ofNat (k + 1) = Int.ofNat k + 1 := rfl
    rw [hsucc]
    omega

-- Theorem 23: Exact beyond-halo stratification J+(x) = L1 disjoint_union B>=2
theorem beyond_halo_disjoint_partition (inCone isLink : Bool) (himp : isLink = true → inCone = true) :
    indBool isLink + indBool (inCone && !isLink) = indBool inCone := by
  cases inCone <;> cases isLink
  · rfl
  · exfalso; exact Bool.noConfusion (himp rfl)
  · rfl
  · rfl

def johnstonStep (L : Nat → Nat → Int) (a b : Int) (J phi : Nat → Int) (x : Nat) : Int :=
  sumRange x (fun y => L x y * (a * J y - b * phi y))

def johnstonIter (L : Nat → Nat → Int) (a b : Int) (J : Nat → Int) : Nat → Nat → Int
  | 0, _ => 0
  | t + 1, x => johnstonStep L a b J (johnstonIter L a b J t) x

private theorem mul_pull_c (u v c w : Int) : u * (v * (c * w)) = c * (u * (v * w)) := by
  have h1 : v * (c * w) = c * (v * w) := by
    rw [← Int.mul_assoc, Int.mul_comm v c, Int.mul_assoc]
  rw [h1, ← Int.mul_assoc, Int.mul_comm u c, Int.mul_assoc]

-- Theorem 24: Exact fixed-background superposition linearity phi(c1*J1 + c2*J2) = c1*phi(J1) + c2*phi(J2)
theorem johnston_retarded_linearity_superposition
    (L : Nat → Nat → Int) (a b c1 c2 : Int) (J1 J2 : Nat → Int) (t : Nat) :
    ∀ x, johnstonIter L a b (fun y => c1 * J1 y + c2 * J2 y) t x =
         c1 * johnstonIter L a b J1 t x + c2 * johnstonIter L a b J2 t x := by
  induction t with
  | zero =>
    intro x; simp [johnstonIter]
  | succ s ih =>
    intro x
    unfold johnstonIter johnstonStep
    have hpt : ∀ y, y < x →
        L x y * (a * (c1 * J1 y + c2 * J2 y) - b * johnstonIter L a b (fun z => c1 * J1 z + c2 * J2 z) s y) =
        c1 * (L x y * (a * J1 y - b * johnstonIter L a b J1 s y)) +
        c2 * (L x y * (a * J2 y - b * johnstonIter L a b J2 s y)) := by
      intro y _
      rw [ih y]
      rw [Int.mul_add a, Int.mul_add b, Int.mul_sub, Int.mul_add, Int.mul_add,
          Int.mul_sub, Int.mul_sub, Int.mul_sub, Int.mul_sub,
          mul_pull_c (L x y) a c1 (J1 y),
          mul_pull_c (L x y) a c2 (J2 y),
          mul_pull_c (L x y) b c1 (johnstonIter L a b J1 s y),
          mul_pull_c (L x y) b c2 (johnstonIter L a b J2 s y)]
      omega
    rw [sumRange_congr x _ _ hpt, sumRange_add, sumRange_mul_left, sumRange_mul_left]

-- Theorem 25: Exact Constructive Doubling vs Destructive Dipole Cancellation at Symmetric Overlap Nodes
theorem johnston_dipole_antisymmetry_and_cancellation
    (L : Nat → Nat → Int) (a b : Int) (J1 J2 : Nat → Int) (t x : Nat)
    (hsym : johnstonIter L a b J1 t x = johnstonIter L a b J2 t x) :
    johnstonIter L a b (fun y => 1 * J1 y + (-1) * J2 y) t x = 0 ∧
    johnstonIter L a b (fun y => 1 * J1 y + 1 * J2 y) t x = 2 * johnstonIter L a b J1 t x := by
  have hdip := johnston_retarded_linearity_superposition L a b 1 (-1) J1 J2 t x
  have hsam := johnston_retarded_linearity_superposition L a b 1 1 J1 J2 t x
  rw [hdip, hsam, hsym]
  constructor <;> omega

-- Theorem 26: Exact Zero Acausal Leakage Outside Union of Two Future Light Cones J+(x1) cup J+(x2)
theorem two_source_zero_acausal_leakage
    (L : Nat → Nat → Int) (a b : Int) (J : Nat → Int)
    (inUnion : Nat → Prop)
    (hJ_supp : ∀ y, J y ≠ 0 → inUnion y)
    (hcone_closed : ∀ y x, y < x → L x y ≠ 0 → inUnion y → inUnion x)
    (t : Nat) :
    ∀ x, ¬ inUnion x → johnstonIter L a b J t x = 0 := by
  induction t with
  | zero => intro x _; rfl
  | succ s ih =>
    intro x hnx
    unfold johnstonIter johnstonStep
    apply sumRange_zero
    intro y hyx
    by_cases hL : L x y = 0
    · rw [hL]; simp
    · have hny : ¬ inUnion y := fun hy => hnx (hcone_closed y x hyx hL hy)
      have hJy : J y = 0 := by
        by_cases hj : J y = 0
        · exact hj
        · exfalso; exact hny (hJ_supp y hj)
      rw [hJy, ih y hny]
      simp

def interactionExcess (vSame vS1 vS2 vVac : Int) : Int := vSame - vS1 - vS2 + vVac

-- Theorem 27: Nonlinear Two-Source Interaction Excess Criterion
theorem nonlinear_interaction_excess_vanishes_if_additive (vSame vS1 vS2 vVac : Int) :
    interactionExcess vSame vS1 vS2 vVac = 0 ↔ vSame - vVac = (vS1 - vVac) + (vS2 - vVac) := by
  unfold interactionExcess
  omega

def q2VarNum (n : Nat) (v : Nat → Int) : Int :=
  Int.ofNat n * sumRange n (fun i => v i * v i) - sumRange n v * sumRange n v

-- Theorem 28: Coordinate-Free Incoming-Null Shear Q2 Numerator is Nonnegative & Vanishes on Isotropic Cones
theorem incoming_null_shear_Q2_nonneg_and_isotropic_zero (n : Nat) (v : Nat → Int) (c : Int) :
    0 ≤ q2VarNum n v ∧ q2VarNum n (fun _ => c) = 0 := by
  have hlag : 2 * q2VarNum n v = sumRange n (fun i => sumRange n (fun j => (v i - v j) * (v i - v j))) := by
    have hexp : ∀ i,
        sumRange n (fun j => (v i - v j) * (v i - v j)) =
        Int.ofNat n * (v i * v i) - 2 * v i * sumRange n v + sumRange n (fun j => v j * v j) := by
      intro i
      have hpt : ∀ j, j < n →
          (v i - v j) * (v i - v j) = (v i * v i + v j * v j) - (2 * v i) * v j := by
        intro j _
        rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm (v j) (v i)]
        have h2 : (2 * v i) * v j = v i * v j + v i * v j := by
          have h2a : 2 * v i = v i + v i := by omega
          rw [h2a, Int.add_mul]
        omega
      rw [sumRange_congr n _ _ hpt, sumRange_sub, sumRange_add, sumRange_const, sumRange_mul_left]
      omega
    have houter :
        sumRange n (fun i => sumRange n (fun j => (v i - v j) * (v i - v j))) =
        sumRange n (fun i => Int.ofNat n * (v i * v i)) -
        sumRange n (fun i => (2 * sumRange n v) * v i) +
        sumRange n (fun _ => sumRange n (fun j => v j * v j)) := by
      have hpt2 : ∀ i, i < n →
          sumRange n (fun j => (v i - v j) * (v i - v j)) =
          (Int.ofNat n * (v i * v i) - (2 * sumRange n v) * v i) + sumRange n (fun j => v j * v j) := by
        intro i _
        rw [hexp i]
        have hc : (2 * sumRange n v) * v i = 2 * v i * sumRange n v := by
          rw [Int.mul_assoc, Int.mul_comm (sumRange n v) (v i), ← Int.mul_assoc]
        omega
      rw [sumRange_congr n _ _ hpt2, sumRange_add, sumRange_sub]
    rw [houter, sumRange_mul_left, sumRange_mul_left, sumRange_const]
    unfold q2VarNum
    rw [Int.mul_sub, Int.mul_assoc]
    omega
  have hnn_dbl : 0 ≤ sumRange n (fun i => sumRange n (fun j => (v i - v j) * (v i - v j))) := by
    apply sumRange_nonneg
    intro i _
    apply sumRange_nonneg
    intro j _
    exact int_sq_nonneg (v i - v j)
  constructor
  · omega
  · unfold q2VarNum
    rw [sumRange_const, sumRange_const]
    have h1 : Int.ofNat n * (Int.ofNat n * (c * c)) = (Int.ofNat n * c) * (Int.ofNat n * c) := by
      rw [mul_pull_c (Int.ofNat n) (Int.ofNat n) c c]
      rw [← Int.mul_assoc, Int.mul_comm c (Int.ofNat n), Int.mul_assoc]
    omega

-- ============================================================================
-- PART 4: Open Sub-Diamonds, Volume Scaling & Standard-B Refinement (Theorems 29..32)
-- ============================================================================

def inOpenAlex (rel : Nat → Nat → Prop) (x y z : Nat) : Prop :=
  rel x z ∧ rel z y

def isLink (rel : Nat → Nat → Prop) (u v : Nat) : Prop :=
  rel u v ∧ ∀ w, ¬ (rel u w ∧ rel w v)

-- Theorem 29: Open Alexandrov sub-diamonds preserve Hasse links identically
theorem open_subdiamond_links_preserved_c12
    (rel : Nat → Nat → Prop)
    (htrans : ∀ a b c, rel a b → rel b c → rel a c)
    (x y u v : Nat)
    (hu : inOpenAlex rel x y u) (hv : inOpenAlex rel x y v) :
    isLink rel u v ↔ (rel u v ∧ ∀ w, inOpenAlex rel x y w → ¬ (rel u w ∧ rel w v)) := by
  constructor
  · intro h
    exact ⟨h.1, fun w _ hmid => h.2 w hmid⟩
  · intro h
    refine ⟨h.1, fun w hmid => h.2 w ?_ hmid⟩
    exact ⟨htrans x u w hu.1 hmid.1, htrans w v y hmid.2 hv.2⟩

-- Theorem 30: Strict UV-seed disjointness for open Alexandrov sub-diamonds anchored at x >= 32
theorem open_subdiamond_disjoint_from_uv32_c12
    (rel : Nat → Nat → Prop)
    (htopo : ∀ a b, rel a b → a < b)
    (x y z : Nat) (hx : 32 ≤ x) (hz : inOpenAlex rel x y z) :
    32 < z := by
  have hxz : x < z := htopo x z hz.1
  omega

-- Theorem 31: Exact Macroscopic Volume Scaling Bookkeeping (128x at N=4096, 256x at N=8192)
theorem scaling_volume_ratios_c12 :
    4096 = 128 * 32 ∧ 8192 = 256 * 32 ∧ 8192 = 2 * 4096 := by
  omega

-- Theorem 32: Strict Refinement of 12-Gate Dodeca Harness + Mirror #14 Conservation
theorem dodeca_strict_refinement_c12
    (g11 g12 m14 : Bool) :
    ((g11 && g12 && m14) = true → (g11 && g12) = true) ∧
    ((g11 && g12) = true → g11 = true) := by
  cases g11 <;> cases g12 <;> cases m14 <;> simp

end C12Kernel

#print axioms C12Kernel.scov_lo_bounds
#print axioms C12Kernel.scov_hi_bounds
#print axioms C12Kernel.scov_small_vbar_reduces_to_fixed_12_64
#print axioms C12Kernel.scov_window_monotone_in_vbar
#print axioms C12Kernel.scov_window_nonempty_gap
#print axioms C12Kernel.ema_convex_bounds_c12
#print axioms C12Kernel.loc_gate_inert_above_threshold_c12
#print axioms C12Kernel.loc_gate_off_below_threshold_c12
#print axioms C12Kernel.sumRange_add
#print axioms C12Kernel.sumRange_sub
#print axioms C12Kernel.sumRange_zero
#print axioms C12Kernel.sumRange_split
#print axioms C12Kernel.sumRange_double_swap
#print axioms C12Kernel.retarded_green_stokes_exact_identity
#print axioms C12Kernel.cauchy_cut_symplectic_flux_invariance
#print axioms C12Kernel.global_retarded_advanced_reciprocity
#print axioms C12Kernel.source_detector_charge_conservation
#print axioms C12Kernel.antisym_global_divergence_zero
#print axioms C12Kernel.symmetric_bd_noether_divergence_identity
#print axioms C12Kernel.symmetric_bd_noether_off_source_zero
#print axioms C12Kernel.two_source_four_region_disjoint_partition
#print axioms C12Kernel.two_source_four_region_count_conservation
#print axioms C12Kernel.beyond_halo_disjoint_partition
#print axioms C12Kernel.johnston_retarded_linearity_superposition
#print axioms C12Kernel.johnston_dipole_antisymmetry_and_cancellation
#print axioms C12Kernel.two_source_zero_acausal_leakage
#print axioms C12Kernel.nonlinear_interaction_excess_vanishes_if_additive
#print axioms C12Kernel.incoming_null_shear_Q2_nonneg_and_isotropic_zero
#print axioms C12Kernel.open_subdiamond_links_preserved_c12
#print axioms C12Kernel.open_subdiamond_disjoint_from_uv32_c12
#print axioms C12Kernel.scaling_volume_ratios_c12
#print axioms C12Kernel.dodeca_strict_refinement_c12
