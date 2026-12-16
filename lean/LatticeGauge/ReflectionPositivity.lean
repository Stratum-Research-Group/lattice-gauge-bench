/-
  4D Periodic Torus Time-Reflection Involution & Finite-Volume Reflection Positivity Core
  Formalizes the time-slice partition `Lambda = Lambda_+ \sqcup Lambda_-` and OS3 positivity
  `0 <= \sum_{i,j} c_i c_j K(i, j)` for factorized positive kernels `K(i, j) = \sum_k w_k f_k(i) f_k(j)`.
  Zero `sorry`, zero custom axioms.
-/

namespace LatticeGauge

/-- 4D periodic lattice site `(t, x, y, z)` with even temporal extent `Lt = 2 * halfLt`. -/
structure Site4D (halfLt Lx Ly Lz : Nat) where
  t : Fin (2 * halfLt)
  x : Fin Lx
  y : Fin Ly
  z : Fin Lz
  deriving DecidableEq, Repr

/-- Time-reflection involution across the half-integer hyperplane `t = halfLt - 1/2`:
    `theta(t, x, y, z) = (2 * halfLt - 1 - t, x, y, z)`. -/
def timeReflect {halfLt Lx Ly Lz : Nat} (s : Site4D halfLt Lx Ly Lz) :
    Site4D halfLt Lx Ly Lz :=
  { t := ⟨2 * halfLt - 1 - s.t.val, by omega⟩
  , x := s.x
  , y := s.y
  , z := s.z }

/-- `timeReflect` is an exact involution: `timeReflect (timeReflect s) = s`. -/
theorem timeReflect_involutive {halfLt Lx Ly Lz : Nat} (s : Site4D halfLt Lx Ly Lz) :
    timeReflect (timeReflect s) = s := by
  cases s with
  | mk t x y z =>
    simp only [timeReflect, Site4D.mk.injEq, Fin.ext_iff]
    exact ⟨by omega, trivial, trivial, trivial⟩

/-- `timeReflect` maps the positive half-lattice `t < halfLt` to `t >= halfLt` and vice versa. -/
theorem timeReflect_flips_half {halfLt Lx Ly Lz : Nat} (s : Site4D halfLt Lx Ly Lz) :
    (timeReflect s).t.val < halfLt ↔ halfLt ≤ s.t.val := by
  simp only [timeReflect]
  omega

/-- Finite-volume Osterwalder-Schrader Reflection Positivity (OS3) core:
    Any factorized Boltzmann kernel `K(i, j) = \sum_{k=0}^{M-1} w_k * f(k, i) * f(k, j)` with `w_k >= 0`
    satisfies `0 <= \sum_{i=0}^{N-1} \sum_{j=0}^{N-1} c_i * c_j * K(i, j)`. -/
def sumFin (n : Nat) (f : Nat → Int) : Int :=
  match n with
  | 0 => 0
  | n + 1 => sumFin n f + f n

theorem sumFin_nonneg (n : Nat) (f : Nat → Int) (h : ∀ i, i < n → 0 ≤ f i) :
    0 ≤ sumFin n f := by
  induction n with
  | zero => simp [sumFin]
  | succ k ih =>
    simp only [sumFin]
    have hk : 0 ≤ sumFin k f := ih (fun i hi => h i (Nat.lt_succ_of_lt hi))
    have hlast : 0 ≤ f k := h k (Nat.lt_succ_self k)
    omega

theorem sumFin_add (n : Nat) (f g : Nat → Int) :
    sumFin n (fun i => f i + g i) = sumFin n f + sumFin n g := by
  induction n with
  | zero => simp [sumFin]
  | succ k ih =>
    simp only [sumFin, ih]
    omega

theorem sumFin_mul_const (n : Nat) (c : Int) (f : Nat → Int) :
    sumFin n (fun i => c * f i) = c * sumFin n f := by
  induction n with
  | zero => simp [sumFin]
  | succ k ih =>
    simp only [sumFin, ih, Int.mul_add]

theorem sumFin_swap (m n : Nat) (f : Nat → Nat → Int) :
    sumFin m (fun i => sumFin n (fun j => f i j)) =
    sumFin n (fun j => sumFin m (fun i => f i j)) := by
  induction m with
  | zero =>
    simp only [sumFin]
    induction n with
    | zero => rfl
    | succ l ihl =>
      change 0 = sumFin l (fun _ => 0) + 0
      rw [← ihl]
      rfl
  | succ k ih =>
    simp only [sumFin]
    rw [ih, ← sumFin_add]

theorem sumFin_congr (n : Nat) (f g : Nat → Int) (h : ∀ i, i < n → f i = g i) :
    sumFin n f = sumFin n g := by
  induction n with
  | zero => simp [sumFin]
  | succ k ih =>
    simp only [sumFin]
    rw [ih (fun i hi => h i (Nat.lt_succ_of_lt hi)), h k (Nat.lt_succ_self k)]

/-- OS3 Quadratic-Form Positivity Theorem:
    If the reflected-plaquette Boltzmann weight decomposes as a non-negative mixture
    `K(i, j) = \sum_{k < M} w_k * f(k, i) * f(k, j)` with `w_k >= 0`, then
    `\sum_{i, j < N} c_i * c_j * K(i, j) = \sum_{k < M} w_k * (\sum_{i < N} c_i * f(k, i))^2 >= 0`. -/
theorem os3_reflection_positivity (N M : Nat) (w : Nat → Int) (f : Nat → Nat → Int) (c : Nat → Int)
    (hw : ∀ k, k < M → 0 ≤ w k) :
    0 ≤ sumFin N (fun i => sumFin N (fun j =>
      c i * c j * sumFin M (fun k => w k * f k i * f k j))) := by
  have h_inner : ∀ i, sumFin N (fun j => c i * c j * sumFin M (fun k => w k * f k i * f k j)) =
      sumFin M (fun k => w k * (c i * f k i) * sumFin N (fun j => c j * f k j)) := by
    intro i
    have h_term : ∀ j, c i * c j * sumFin M (fun k => w k * f k i * f k j) =
        sumFin M (fun k => w k * (c i * f k i) * (c j * f k j)) := by
      intro j
      rw [← sumFin_mul_const]
      apply sumFin_congr
      intro k _
      grind
    have h_sum_term :
        sumFin N (fun j => c i * c j * sumFin M (fun k => w k * f k i * f k j)) =
        sumFin N (fun j => sumFin M (fun k => w k * (c i * f k i) * (c j * f k j))) :=
      sumFin_congr N _ _ (fun j _ => h_term j)
    rw [h_sum_term, sumFin_swap N M]
    apply sumFin_congr
    intro k _
    rw [← sumFin_mul_const]
  have h_outer :
      sumFin N (fun i => sumFin N (fun j => c i * c j * sumFin M (fun k => w k * f k i * f k j))) =
      sumFin N (fun i => sumFin M (fun k => w k * (c i * f k i) * sumFin N (fun j => c j * f k j))) :=
    sumFin_congr N _ _ (fun i _ => h_inner i)
  rw [h_outer, sumFin_swap N M]
  apply sumFin_nonneg
  intro k hk
  have h_factor : sumFin N (fun i => w k * (c i * f k i) * sumFin N (fun j => c j * f k j)) =
      w k * (sumFin N (fun j => c j * f k j) * sumFin N (fun j => c j * f k j)) := by
    have h_step : ∀ i, w k * (c i * f k i) * sumFin N (fun j => c j * f k j) =
        (w k * sumFin N (fun j => c j * f k j)) * (c i * f k i) := by
      intro i
      grind
    have h_s :
        sumFin N (fun i => w k * (c i * f k i) * sumFin N (fun j => c j * f k j)) =
        sumFin N (fun i => (w k * sumFin N (fun j => c j * f k j)) * (c i * f k i)) :=
      sumFin_congr N _ _ (fun i _ => h_step i)
    rw [h_s, sumFin_mul_const N (w k * sumFin N (fun j => c j * f k j)) (fun i => c i * f k i)]
    exact Int.mul_assoc _ _ _
  rw [h_factor]
  have hsq : 0 ≤ sumFin N (fun j => c j * f k j) * sumFin N (fun j => c j * f k j) := by
    rcases Int.le_total 0 (sumFin N (fun j => c j * f k j)) with h | h
    · exact Int.mul_nonneg h h
    · have hneg : 0 ≤ -sumFin N (fun j => c j * f k j) := Int.neg_nonneg_of_nonpos h
      simpa [Int.neg_mul, Int.mul_neg] using Int.mul_nonneg hneg hneg
  exact Int.mul_nonneg (hw k hk) hsq

end LatticeGauge
