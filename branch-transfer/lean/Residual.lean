import Std

/-!
Local steps of the counting argument. All expressions are in rational
arithmetic. Each history can have a different ticket amount. The enumeration
and the product-law comparison are proved in the accompanying notes.
-/

namespace C90.Residual

-- Y ≤ X are the actual and completed loads relative to the threshold.
-- A ticket is inside both the hinge budget and the missing-column budget.
theorem ticket (X Y a : Rat) (h : Y ≤ X)
    (ha : a ≤ max 0 X) (hb : a ≤ X-Y) :
    max 0 Y + a ≤ max 0 X := by
  grind

-- At a subcritical node r=1/(1-x). The scalar comparison exceeds
-- both branches by at least (c-r) times the smaller of B and 1-x.
theorem saving (x r c b v : Rat) (hr : r*(1-x)=1) (hc : r ≤ c) :
    max (v+r*b) (v+1+c*(x+b-1)) + (c-r)*min b (1-x) = v+c*b := by
  by_cases h : b ≤ 1-x
  · have z := Rat.mul_nonneg (show 0 ≤ c-r by grind) (show 0 ≤ 1-x-b by grind)
    simp only [Rat.min_def,Rat.max_def]
    repeat' split
    all_goals grind
  · have z := Rat.mul_nonneg (show 0 ≤ c-r by grind) (show 0 ≤ b-(1-x) by grind)
    simp only [Rat.min_def,Rat.max_def]
    repeat' split
    all_goals grind

-- Every candidate kernel pays for a miss and one exact first power.
-- Here b bounds the mean downstream payment conditional on a hit.
theorem kernel (r c p a b f : Rat)
    (hr : 1 ≤ r) (hl : r ≤ c) (ha : 0 ≤ a) (hb : 0 ≤ b) (hf : f ≤ b) :
    (p-c)*a+f ≤ (p-r)*a+r*b := by
  have x := Rat.mul_nonneg (show 0 ≤ c-r by grind) ha
  have y := Rat.mul_nonneg (show 0 ≤ r-1 by grind) hb
  grind

-- If an earlier hit is added, the increment g of the hinge controls
-- how many new units can be paid. Either the hinge was zero before,
-- or the gain is at least h-w. I is a lower bound on g.
theorem net (m h w g t I : Rat)
    (hm : 0 ≤ m) (hh : w ≤ h) (hw : 0 ≤ w)
    (ht : t ≤ m*h) (hg : 0 ≤ g) (hi : I ≤ g)
    (hcase : t ≤ m*g ∨ h-w ≤ g) (hcap : m*h ≤ h-w) :
    (h-w-m*h)*I ≤ (h-w)*(g-t) := by
  have s := Rat.mul_nonneg (show 0 ≤ h-w-m*h by grind) (show 0 ≤ g-I by grind)
  rcases hcase with small | large
  · have a := Rat.mul_nonneg (show 0 ≤ h-w by grind)
      (show 0 ≤ m*g-t by grind)
    have b := Rat.mul_nonneg (Rat.mul_nonneg hm hw) hg
    grind
  · have a := Rat.mul_nonneg (show 0 ≤ h-w by grind)
      (show 0 ≤ m*h-t by grind)
    have b := Rat.mul_nonneg (Rat.mul_nonneg hm
      (show 0 ≤ h by grind)) (show 0 ≤ g-(h-w) by grind)
    grind

-- The global ticket bound counts rows that really occur.
theorem count (q u a cost v n cap : Rat)
    (h : q ≤ u-a-cost) (h1 : v-a ≤ n*cap) :
    v-(u-q-cost) ≤ n*cap := by grind

#print axioms ticket
#print axioms saving
#print axioms kernel
#print axioms net
#print axioms count
end C90.Residual
