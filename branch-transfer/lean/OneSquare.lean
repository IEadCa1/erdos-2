import Std

/-!
Local rational identities for the two allocations at a prefix, the
positive-variation argument and the count conversion in ONE_SQUARE.md.
-/
namespace C90.OneSquare

def hinge (h t : Rat) := max 0 (h-t)

theorem increase (x y t : Rat) (le : x ≤ y) :
    0 ≤ hinge y t - hinge x t ∧ hinge y t - hinge x t ≤ y-x := by
  simp only [hinge,Rat.max_def]
  grind

theorem pair (h r t : Rat) (rh : h ≤ r) :
    0 ≤ hinge r t - hinge h t ∧
    hinge r t - hinge h t ≤ r-h ∧
    hinge h t + (hinge r t - hinge h t) = hinge r t := by
  have := increase h r t rh
  grind

theorem retained (x y bill new rate : Rat) (h : x ≤ y)
    (pos : 0 ≤ rate) (le : rate ≤ 1)
    (a : bill = rate*x) (b : new = rate*y) :
    bill ≤ new ∧ new-bill ≤ y-x := by
  have := Rat.mul_nonneg pos (show 0 ≤ y-x by grind)
  have := Rat.mul_nonneg (show 0 ≤ 1-rate by grind) (show 0 ≤ y-x by grind)
  grind

theorem monotoneNet (prior after paid raised h T : Rat)
    (hh : 0 ≤ h) (gross : 3*h ≤ 2*(after-prior))
    (subset : raised-paid ≤ hinge (3*h) T - hinge (3*h/2) T) :
    prior-paid ≤ after-raised := by
  have := increase (3*h/2) (3*h) T (by grind)
  grind

theorem rebate (gross fee charge change x : Rat)
    (h : x ≤ gross)
    (added : change ≤ charge)
    (keep : fee+change ≤ gross) :
    max 0 (x-fee-charge) ≤ gross-fee-change := by
  simp only [Rat.max_def]
  grind

theorem histories (w missing bonus : Rat)
    (b : 0 ≤ missing) :
    min 1 w * missing + w * bonus ≤ w * (missing+bonus) := by
  have := Rat.mul_nonneg (show 0 ≤ w-min 1 w by grind) b
  grind

theorem count (gap v0 v1 gain n : Rat)
    (bound : gap ≥ v0+v1+gain-n/2251799813685248) :
    n ≥ 2251799813685248*(v0+v1+gain-gap) := by grind

#print axioms increase
#print axioms pair
#print axioms retained
#print axioms monotoneNet
#print axioms rebate
#print axioms histories
#print axioms count
end C90.OneSquare
