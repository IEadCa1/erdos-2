import Std

/-! Local contact and diagonal inequalities in CONTRAST_BUDGET.md. -/
namespace C90.ContrastCost

theorem partiallyFilled (a b x y : Rat)
    (ua : a≤1) (ub : b≤1)
    (ax : -a≤x) (xa : x≤a) (by' : -b≤y) (yb : y≤b) :
    0≤a*b+x*y ∧ 1+x*y-(1-a)-(1-b)≤a*b+x*y := by
  have h:=Rat.mul_nonneg (show 0≤1-a by grind) (show 0≤1-b by grind)
  have p:=Rat.mul_nonneg (show 0≤a+x by grind) (show 0≤b+y by grind)
  have m:=Rat.mul_nonneg (show 0≤a-x by grind) (show 0≤b-y by grind)
  grind

theorem diagonalFee (a x d c l used : Rat)
    (ha : 0≤a) (ua : a≤1) (ax : -a≤x) (xa : x≤a) (hd : 0≤d) :
    -d-max 0 (l+used-d-c) ≤ -d*(x*x)+(c-l-used)*(1-a) := by
  have h:=Rat.mul_nonneg (show 0≤a+x by grind) (show 0≤a-x by grind)
  have v:=Rat.mul_nonneg ha (show 0≤1-a by grind)
  have u:=Rat.mul_nonneg hd (show 0≤a-x*x by grind)
  have w:=Rat.mul_nonneg (show 0≤1-a by grind) (show 0≤max 0 (l+used-d-c) - (l+used-d-c) by grind)
  have z:=Rat.mul_nonneg ha (show 0≤max 0 (l+used-d-c) by grind)
  grind

theorem iteratedBound (R P f g B : Rat)
    (beg : f≤B) (lo : 0≤f) (price : g+P≤R+f*f/4) :
    g≤max 0 (R-P+B*B/4) := by
  have a:=Rat.mul_nonneg (show 0≤B-f by grind) (show 0≤B+f by grind)
  grind

theorem siblingCancellation (a b r : Rat) :
    (a-r)-(b-r)=a-b := by grind

end C90.ContrastCost

#print axioms C90.ContrastCost.partiallyFilled
#print axioms C90.ContrastCost.diagonalFee
#print axioms C90.ContrastCost.iteratedBound
#print axioms C90.ContrastCost.siblingCancellation
