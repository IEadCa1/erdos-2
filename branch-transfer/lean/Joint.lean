import Std

/-!
The local rational inequalities of JOINT.md. A mass at a fixed binary
point, restricted to one ternary cell, is measured before normalization.
The CRT partition, order of insertion and positive support expansion are
separate arguments in the paper.
-/
namespace C90.Joint

theorem loss (qa qo sa so l t : Rat) (ha : l*sa=t*qa) (ho : l*so=qo) :
    qa-qo-l*(sa-so)=(1-t)*qa := by grind

-- The outside part includes assignments avoiding 3. The inside part
-- has the smaller budget p*(s-w).
theorem cell (b s w p outside inside other : Rat)
    (hp : p ≤ 1) (h : w ≤ s)
    (ho : outside + other ≤ b-s) (hi : inside ≤ p*(s-w)) :
    w+outside+inside ≤ b-other := by
  have a := Rat.mul_nonneg (show 0 ≤ 1-p by grind) (show 0 ≤ s-w by grind)
  grind

-- The omitted mass of a fine label is bounded by its missing allowance.
theorem suffix (x used q a : Rat)
    (h : x-used ≤ (1-a)*q) (h0 : 0 ≤ used) :
    max 0 (x-(1-a)*q) ≤ used := by
  simp only [Rat.max_def]
  split <;> grind

-- The negative coefficient is kept on the actual increment. Only
-- the nonnegative majorant is used for the upper insertion price.
theorem signed (c r d v upper lower : Rat)
    (hc : 0 ≤ c) (hr : r ≤ c) (hd : 0 ≤ d)
    (hv : 0 ≤ v) (hu : v ≤ upper) (hl : lower ≤ v) :
    (r-d)*v ≤ c*upper-d*lower := by
  have a := Rat.mul_nonneg (show 0 ≤ c-r by grind) hv
  have b := Rat.mul_nonneg hc (show 0 ≤ upper-v by grind)
  have e := Rat.mul_nonneg hd (show 0 ≤ v-lower by grind)
  grind

theorem fifth (r b c d : Rat) (h : 5*r/4-b/4 ≤ c) :
    r-d ≤ (4*c+b)/5-d := by grind

theorem simultaneous (x m y v u d l : Rat)
    (h : x ≤ m-d*v) (hp : m ≤ y-u)
    (hd : 0 ≤ d) (hl : l ≤ v) :
    x ≤ y-u-d*l := by
  have e := Rat.mul_nonneg hd (show 0 ≤ v-l by grind)
  grind

#print axioms loss
#print axioms cell
#print axioms suffix
#print axioms signed
#print axioms fifth
#print axioms simultaneous
end C90.Joint
