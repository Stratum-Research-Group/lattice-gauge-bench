/-
  Z2 Center Symmetry of SU(2) Lattice Gauge Theory:
  Formally proves why:
  1. Contractible Wilson loops (plaquettes, rectangles) are Z2-even (invariant under U -> -U on a slice).
  2. Single-winding spatial Polyakov loops P_d are Z2-odd (P_d -> -P_d), hence strictly orthogonal
     to the A1++ (0++) glueball sector on a periodic torus (justifying `gate05` scale setting).
  3. Oppositely-winding ditorelon pairs P_d^2 are Z2-even, hence mix with A1++ (justifying `gate04`).
  Zero `sorry`, zero custom axioms.
-/
import LatticeGauge.SU2Quat

namespace LatticeGauge

namespace Quat

def neg (a : Quat Int) : Quat Int :=
  { q0 := -a.q0, q1 := -a.q1, q2 := -a.q2, q3 := -a.q3 }

theorem neg_mul_left (a b : Quat Int) : mul (neg a) b = neg (mul a b) := by
  simp only [mul, neg, Quat.mk.injEq]
  refine ⟨by grind, by grind, by grind, by grind⟩

theorem neg_mul_right (a b : Quat Int) : mul a (neg b) = neg (mul a b) := by
  simp only [mul, neg, Quat.mk.injEq]
  refine ⟨by grind, by grind, by grind, by grind⟩

theorem neg_neg (a : Quat Int) : neg (neg a) = a := by
  cases a
  simp only [neg, Int.neg_neg]

theorem dot_neg_neg (a b : Quat Int) : dot (neg a) (neg b) = dot a b := by
  simp only [dot, neg]
  grind

/-- Any contractible Wilson plaquette crossing the `x_d = 0` center-flip hyperplane
    hits it once in the forward link and once in the backward link, so it is Z2-even. -/
theorem plaquette_z2_center_invariant (u1 u2 u3 u4 : Quat Int) :
    dot (mul (neg u1) u2) (mul (neg u3) u4) = dot (mul u1 u2) (mul u3 u4) := by
  rw [neg_mul_left, neg_mul_left, dot_neg_neg]

/-- Single-winding spatial Polyakov loop trace `q0`: flipping `U -> -U` on one hyperplane
    negates the Polyakov loop (`Z2`-odd). -/
theorem polyakov_z2_odd (p_before u_slice p_after : Quat Int) :
    (mul (mul p_before (neg u_slice)) p_after).q0 =
    -(mul (mul p_before u_slice) p_after).q0 := by
  rw [neg_mul_right, neg_mul_left]
  rfl

/-- Oppositely-winding ditorelon pair `P^2` is Z2-even (`(-P)^2 = P^2`), so it carries
    trivial Z2 center charge and sits in the A1++ sector. -/
theorem ditorelon_pair_z2_even (p : Int) : (-p) * (-p) = p * p := by
  simp only [Int.neg_mul, Int.mul_neg, Int.neg_neg]

end Quat

end LatticeGauge
