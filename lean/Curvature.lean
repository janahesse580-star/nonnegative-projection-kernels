import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum

/- Algebra used in Part I, Appendix A. The field is arbitrary. -/
namespace Curvature

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

def q (l b : K) := (1 - l*b)/(2*b)
def flow (l b u : K) := 4*u*(q l b-u) - l*(b-q l b)
def defect (x b : K) := x^2 + 4*x*b^2 - 1
def centered (l b r : K) :=
  2*l*r*(1-l*b) - b*r^2 + 2*l^3*((1-l*b)-2*b^2)

/-- Complete the square in the curvature derivative. -/
theorem complete_square (l b u : K) (hb : 0 < b) :
    flow l b u = -(defect (l*b) b)/(4*b^2) - (2*u - q l b)^2 := by
  unfold flow q defect
  field_simp
  ring

/-- The polynomial evaluated in the centered real-ball computation. -/
theorem centered_eq (l b u : K) (hb : 0 < b) :
    centered l b (4*l*u) = 4*b*l^2 * flow l b u := by
  unfold centered flow q
  field_simp
  ring

theorem centered_sign (l b u : K) (hl : 0 < l) (hb : 0 < b) :
    0 < centered l b (4*l*u) ↔ 0 < flow l b u := by
  rw [centered_eq l b u hb]
  exact mul_pos_iff_of_pos_left (by positivity)

theorem negative_of_defect (l b u : K) (hb : 0 < b) (hd : 0 < defect (l*b) b) :
    flow l b u < 0 := by
  rw [complete_square l b u hb]
  have h : 0 < defect (l*b) b / (4*b^2) := by positivity
  rw [neg_div]
  linarith [sq_nonneg (2*u - q l b)]

/-- If x' = (x/b)(1-x-2b²) and b' = 1-x, this is 2 b x times D'. -/
def scaledDerivative (x b : K) :=
  2*x*((2*x+4*b^2)*(x*(1-x-2*b^2)) + 8*x*b^2*(1-x))

omit [LinearOrder K] [IsStrictOrderedRing K] in
theorem derivative_identity (x b : K) :
    scaledDerivative x b =
      (1-x)^2 * (4*x + 3*x^2 - 1) -
      defect x b * (4*b^2*x + 7*x^2 - 6*x + 1) := by
  unfold scaledDerivative defect
  ring

theorem positive_at_zero (x b : K) (hx : 1/2 ≤ x) (hu : x < 1)
    (hd : defect x b = 0) : 0 < scaledDerivative x b := by
  rw [derivative_identity, hd, zero_mul, sub_zero]
  have h1 : 0 < 1-x := sub_pos.mpr hu
  have h2 : 0 < 4*x + 3*x^2 - 1 := by linarith [sq_nonneg x]
  exact mul_pos (by positivity) h2

/-- Change of variables between the logarithm and the centered polynomial. -/
theorem shifted_square (T l : K) (hl : 0 < l) :
    4*l*(T/l-l/4) = 4*T-l^2 := by
  field_simp

/-- Algebraic chain rule for the flow after substituting the two ODEs.
    The differentiability and the ODEs themselves are proved in the paper. -/
theorem slope_identity (l b u : K) (hb : 0 < b) :
    let v := 1-l*b
    let dl := -2*l*b
    let du := 2*b*(u-q l b)
    let dq := -(q l b)/b+l*b
    let dp := 4*b*(q l b-u)+l*b-v/(2*b^2)
    4*du*(q l b-u) + 4*u*(dq-du) - dl*(b-q l b) - l*(v-dq) =
      (l*(l*b) + 2*b*(l*b) + 2*(2*u-q l b)*dp) - (v/(2*b^3) + l*v) := by
  dsimp only
  unfold q
  field_simp
  ring

/-- The actual difference tested on both outer blocks of the compact cover. -/
theorem box_identity (l b u : K) (hb : 0 < b) :
    flow l b u = 1/(4*b^2) - (l^2/4 + l*b + (2*u - q l b)^2) := by
  rw [complete_square l b u hb]
  unfold defect
  field_simp
  ring

#print axioms slope_identity
#print axioms box_identity
#print axioms complete_square
#print axioms centered_eq
#print axioms centered_sign
#print axioms negative_of_defect
#print axioms derivative_identity
#print axioms positive_at_zero
#print axioms shifted_square
end Curvature
