import Std

/-!
Local calculations used in FOUR_FLAGS.md and BEYOND_UPPER.md.
The necessary assumptions on ideal functions, the interpretation of
labels and the facet and ray enumerations are outside this file.
-/
namespace C90.FourFlags

theorem branch (cR fR xR yR xS yS bS cS dS : Rat)
    (h0 : 0 ≤ xR) (h1 : xR-yR ≤ 2*(fR-cR))
    (ho : yR ≤ yS) (h2 : yS-xS ≤ 2*(cS-bS)) (cap : xS ≤ dS) :
    2*(cR-fR) ≤ dS+2*(cS-bS) := by grind

theorem hidden (q B C D J F : Rat)
    (hq : 2 ≤ q) (hd : 0 ≤ D)
    (direct : 2*q*(B-C) ≤ D)
    (test : J ≤ D+2*(C-B)) (low : 2*(C-F) ≤ J) :
    let E := max ((q-1)*D) (q*J)
    0 ≤ E ∧ E ≤ q*(D+2*(C-B)) ∧ 2*q*(C-F) ≤ E := by
  have hp : 0 ≤ q := by grind
  have a := Rat.mul_nonneg hp (show 0 ≤ D+2*(C-B)-J by grind)
  have b := Rat.mul_nonneg hp (show 0 ≤ J-2*(C-F) by grind)
  have h := Rat.mul_nonneg (show 0 ≤ q-1 by grind) hd
  simp only [Rat.max_def]
  split <;> grind

theorem bothPresent (x y x' y' : Rat) :
    (x'+y)/2 + (x+y')/2 = (x+y)/2 + (x'+y')/2 := by grind

theorem mixedBranch (a b x y z : Rat) (h : y-x ≤ 2*(b-a)) :
    a+(y+z)/2 ≤ b+(x+z)/2 := by grind

theorem upperOnly (u v w d b t h a : Rat)
    (start : d ≤ u) (forward : u ≤ v) (backward : v-w ≤ b-t)
    (up : w ≤ h-a) : d-(b-t)-(h-a) ≤ 0 := by grind

-- A sharp relaxation. The statements involving q are cleared of
-- denominators. z is the value at the final level of the full row.
theorem separation (q z a b d theta : Rat)
    (hq : 2 ≤ q) (h : theta ≤ d) (ha : theta ≤ a)
    (hd : d+a ≤ b) (hz : (q-1)*b+a ≤ q*z) :
    (2*q-1)*theta ≤ q*z := by
  have := Rat.mul_nonneg (show 0 ≤ q-1 by grind) (show 0 ≤ b-2*theta by grind)
  grind

#print axioms branch
#print axioms hidden
#print axioms bothPresent
#print axioms mixedBranch
#print axioms upperOnly
#print axioms separation
end C90.FourFlags
