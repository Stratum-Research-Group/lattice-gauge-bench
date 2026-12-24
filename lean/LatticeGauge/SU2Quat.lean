/-
  SU(2) Unit-Quaternion Algebra & Over-Relaxation Reflection Invariants
  Matches `src/su2/su2_quat.h` and `0.LeanMathlibs_proofed/SRG/CayleyNormPreservation.lean`.
  Zero `sorry`, zero custom axioms.
-/

namespace LatticeGauge

structure Quat (α : Type) where
  q0 : α
  q1 : α
  q2 : α
  q3 : α
  deriving Repr, DecidableEq

namespace Quat

def mul (a b : Quat Int) : Quat Int :=
  { q0 := a.q0 * b.q0 - a.q1 * b.q1 - a.q2 * b.q2 - a.q3 * b.q3
  , q1 := a.q0 * b.q1 + a.q1 * b.q0 + a.q2 * b.q3 - a.q3 * b.q2
  , q2 := a.q0 * b.q2 - a.q1 * b.q3 + a.q2 * b.q0 + a.q3 * b.q1
  , q3 := a.q0 * b.q3 + a.q1 * b.q2 - a.q2 * b.q1 + a.q3 * b.q0 }

def conj (a : Quat Int) : Quat Int :=
  { q0 := a.q0, q1 := -a.q1, q2 := -a.q2, q3 := -a.q3 }

def dot (a b : Quat Int) : Int :=
  a.q0 * b.q0 + a.q1 * b.q1 + a.q2 * b.q2 + a.q3 * b.q3

def normSq (a : Quat Int) : Int :=
  dot a a

def unit : Quat Int :=
  { q0 := 1, q1 := 0, q2 := 0, q3 := 0 }

private theorem sq_nonneg (x : Int) : 0 ≤ x * x := by
  rcases Int.le_total 0 x with hx | hx
  · exact Int.mul_nonneg hx hx
  · have hnx : 0 ≤ -x := Int.neg_nonneg_of_nonpos hx
    have h := Int.mul_nonneg hnx hnx
    simpa [Int.neg_mul, Int.mul_neg] using h

/-- Euler four-square identity: `normSq (mul a b) = normSq a * normSq b`.
    Proves SU(2) group multiplication preserves `det(U) = 1`. -/
theorem normSq_mul (a b : Quat Int) : normSq (mul a b) = normSq a * normSq b := by
  simp only [normSq, dot, mul]
  grind

/-- Conjugation preserves norm-squared. -/
theorem normSq_conj (a : Quat Int) : normSq (conj a) = normSq a := by
  simp only [normSq, dot, conj, Int.neg_mul, Int.mul_neg, Int.neg_neg]

/-- `normSq` is non-negative. -/
theorem normSq_nonneg (a : Quat Int) : 0 ≤ normSq a := by
  simp only [normSq, dot]
  have h0 : 0 ≤ a.q0 * a.q0 := sq_nonneg a.q0
  have h1 : 0 ≤ a.q1 * a.q1 := sq_nonneg a.q1
  have h2 : 0 ≤ a.q2 * a.q2 := sq_nonneg a.q2
  have h3 : 0 ≤ a.q3 * a.q3 := sq_nonneg a.q3
  omega

/-- Over-relaxation reflection `u' = 2*(u·v)*v - u` (in scaled integer form `2*(u·v)*v - (v·v)*u`):
    preserves `u' · v = (v · v) * (u · v)` (local Wilson action conservation). -/
def overrelaxScaled (u v : Quat Int) : Quat Int :=
  let d := 2 * dot u v
  let nv := normSq v
  { q0 := d * v.q0 - nv * u.q0
  , q1 := d * v.q1 - nv * u.q1
  , q2 := d * v.q2 - nv * u.q2
  , q3 := d * v.q3 - nv * u.q3 }

theorem overrelaxScaled_preserves_dot (u v : Quat Int) :
    dot (overrelaxScaled u v) v = normSq v * dot u v := by
  simp only [overrelaxScaled, dot, normSq]
  grind

/-- **Heat-bath rotation unitarity** (mirrors `SRG/CayleyNormPreservation.lean`):
    if `x` and `v` are unit quaternions (`normSq = 1`), then `mul x v` is unit. -/
theorem normSq_mul_eq_one {x v : Quat Int} (hx : normSq x = 1) (hv : normSq v = 1) :
    normSq (mul x v) = 1 := by
  rw [normSq_mul, hx, hv]
  rfl

/-- **Over-relaxation reflection unitarity**:
    for any `u` and `v`, `normSq (overrelaxScaled u v) = (normSq v)^2 * normSq u`. -/
theorem normSq_overrelaxScaled (u v : Quat Int) :
    normSq (overrelaxScaled u v) = normSq v * normSq v * normSq u := by
  simp only [overrelaxScaled, normSq, dot]
  grind

/-- If `u` and `v` are unit quaternions, then the over-relaxation reflection
    `overrelaxScaled u v = 2*(u·v)*v - u` is exactly unit (`normSq = 1`). -/
theorem normSq_overrelaxScaled_eq_one {u v : Quat Int} (hu : normSq u = 1) (hv : normSq v = 1) :
    normSq (overrelaxScaled u v) = 1 := by
  rw [normSq_overrelaxScaled, hv, hu]
  rfl

end Quat

end LatticeGauge
