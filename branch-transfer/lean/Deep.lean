import Std

/-! Local inequalities for the omitted pairs at binary depths above D. -/
namespace C90.Deep

theorem absorb (g h w v z p : Rat)
    (hw : 0 ≤ w) (hz : 0 ≤ z) (hv : z ≤ v)
    (h0 : g ≤ h+w) (hp : w ≤ p) :
    g*z ≤ h*z+p*v := by
  have a := Rat.mul_nonneg (show 0 ≤ h+w-g by grind) hz
  have b := Rat.mul_nonneg hw (show 0 ≤ v-z by grind)
  have c := Rat.mul_nonneg (show 0 ≤ p-w by grind) (show 0 ≤ v by grind)
  grind

theorem hinge (d s x y : Rat) (h : x ≤ y) :
    min d (max 0 (s-x))-min d (max 0 (s-y)) ≤ y-x := by
  simp only [Rat.min_def,Rat.max_def]
  split <;> split <;> grind

-- The smaller of the unclipped abscissa and the cap radius is r.
-- Here x and y stand for the positive parts of 1 minus the two loads.
theorem cap (x y r d g l : Rat) (hr : 0 ≤ r) (hc : r ≤ x)
    (hy : x ≤ y) (hd : g*r*r=d)
    (hg : 0 ≤ g) (hl : 0 ≤ l) :
    min d (g*y*y)-min d (g*x*x) ≤ l*(y-x) := by
  have k := Rat.mul_nonneg (show 0 ≤ x-r by grind) (show 0 ≤ x+r by grind)
  have a := Rat.mul_nonneg hg k
  have b := Rat.mul_nonneg hl (show 0 ≤ y-x by grind)
  simp only [Rat.min_def]
  split <;> split <;> grind

theorem grow (x y r g l : Rat) (hy : x ≤ y)
    (hr : y ≤ r) (hg : 0 ≤ g) (hl : 2*g*r ≤ l) :
    g*y*y-g*x*x ≤ l*(y-x) := by
  have a := Rat.mul_nonneg hg (show 0 ≤ 2*r-y-x by grind)
  have b := Rat.mul_nonneg (show 0 ≤ l-2*g*r by grind) (show 0 ≤ y-x by grind)
  have c := Rat.mul_nonneg a (show 0 ≤ y-x by grind)
  grind

#print axioms absorb
#print axioms hinge
#print axioms cap
#print axioms grow
end C90.Deep
