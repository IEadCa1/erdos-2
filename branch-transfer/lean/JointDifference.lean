import Std

/-!
Rational lemmas for JOINT_DIFFERENCE.md. The parameters b and B are
the two ordinary future increments, so increasing differences gives b ≤ B.
The combinatorial derivation of that premise and the large integer checks
are separate.
-/
namespace C90.JointDifference

theorem low (b B k c u h f F : Rat)
    (rise : b ≤ B) (lo : u ≤ k) (hi : k ≤ c) :
    max (f+k*b) (f+h+c*b) + ((F-f)+u*(B-b)) ≤
      max (F+k*B) (F+h+c*B) := by
  have kstep := Rat.mul_nonneg (show 0 ≤ k-u by grind) (show 0 ≤ B-b by grind)
  have cstep := Rat.mul_nonneg (show 0 ≤ c-u by grind) (show 0 ≤ B-b by grind)
  simp only [Rat.max_def]
  grind

theorem high (g G b B c u f F h : Rat)
    (rise : b ≤ B) (hi : u ≤ c) (charge : h ≤ G-g) :
    (g+f+c*b)+h+(F-f)+u*(B-b) ≤ G+F+c*B := by
  have := Rat.mul_nonneg (show 0 ≤ c-u by grind) (show 0 ≤ B-b by grind)
  grind

theorem fullMiss (M H l c : Rat) (step : M ≤ H) (price : l ≤ c) :
    (1-l)*M+l*H ≤ (1-c)*M+c*H := by
  have := Rat.mul_nonneg (show 0 ≤ c-l by grind) (show 0 ≤ H-M by grind)
  grind

theorem charge (x y t u : Rat) (loads : y ≤ x) (one : u ≤ x-y)
    (cost : u ≤ max 0 (x-t)) :
    max 0 (y-t)+u ≤ max 0 (x-t) := by grind

theorem addParts (x y t : Rat) (pos : 0 ≤ y) (r : Rat) (hr : 1 ≤ r) :
    max 0 (x-t)+r*(max 0 (x+y-t)-max 0 (x-t)) ≤ max 0 (x+r*y-t) := by
  have a := Rat.mul_nonneg (show 0 ≤ r-1 by grind) pos
  by_cases h : x ≤ t
  · have b := Rat.mul_nonneg (show 0 ≤ r-1 by grind) (show 0 ≤ t-x by grind)
    by_cases g : x+y ≤ t
    · rw [show max 0 (x+y-t) = 0 by grind,show max 0 (x-t) = 0 by grind]
      grind
    · rw [show max 0 (x+y-t) = x+y-t by grind,show max 0 (x-t) = 0 by grind]
      grind
  · rw [show max 0 (x+y-t) = x+y-t by grind,show max 0 (x-t) = x-t by grind]
    grind

theorem forced (r p s : Rat) (positive : 0 < r) (divisor : 0 < p) :
    r/p*(p/r*s) = s := by
  have hr : r ≠ 0 := by grind
  have hp : p ≠ 0 := by grind
  calc
    r/p*(p/r*s) = (r/r)*(p/p)*s := by
      simp only [Rat.div_def]
      grind
    _ = s := by simp only [Rat.div_def, Rat.mul_inv_cancel _ hr, Rat.mul_inv_cancel _ hp, Rat.one_mul]

theorem interpolate (t a b u v x : Rat) (left : a ≤ 1) (right : b ≤ 1)
    (lo : 0 ≤ t) (hi : t ≤ 1) (al : a ≤ u) (br : b ≤ v)
    (mean : t*u+(1-t)*v ≤ x) :
    t*a+(1-t)*b ≤ min 1 x := by
  have z := Rat.mul_nonneg lo (show 0 ≤ 1-a by grind)
  have w := Rat.mul_nonneg (show 0 ≤ 1-t by grind) (show 0 ≤ 1-b by grind)
  have p := Rat.mul_nonneg lo (show 0 ≤ u-a by grind)
  have q := Rat.mul_nonneg (show 0 ≤ 1-t by grind) (show 0 ≤ v-b by grind)
  grind

theorem prefixRebate (u v a b c : Rat)
    (hu : 0 ≤ u) (hv : u ≤ v) (hc : b ≤ c) (ha : a ≤ c) :
    v*b+u*max 0 (a-b) ≤ v*c := by
  have x := Rat.mul_nonneg hu (show 0 ≤ c-a by grind)
  have y := Rat.mul_nonneg (show 0 ≤ v-u by grind) (show 0 ≤ c-b by grind)
  have z := Rat.mul_nonneg (show 0 ≤ v by grind) (show 0 ≤ c-b by grind)
  by_cases h : 0 ≤ a-b
  · rw [show max 0 (a-b) = a-b by grind]; grind
  · rw [show max 0 (a-b) = 0 by grind]; grind

#print axioms low
#print axioms high
#print axioms fullMiss
#print axioms charge
#print axioms addParts
#print axioms forced
#print axioms interpolate
#print axioms prefixRebate
end C90.JointDifference
