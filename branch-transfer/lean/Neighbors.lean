import Std

/-!
Local estimates for parity prices with common neighbors.
The arithmetic table and the passage from the covering comparison to the
adjusted contrast bound are separate steps in NEIGHBORS.md.
-/
namespace C90.Neighbors

-- A row can be thinned to a common proportion while reserving its absent mass.
theorem missing (a L c p r : Rat)
    (ha : a ≤ 1) (hp : 0 ≤ p) (hr : r ≤ 1) (hc : r*L ≤ c-L) :
    r*(p+L*(1-a)) ≤ p+(c-L)*(1-a) := by
  have k := Rat.mul_nonneg (show 0 ≤ 1-r by grind) hp
  have h := Rat.mul_nonneg (show 0 ≤ c-L-r*L by grind) (show 0 ≤ 1-a by grind)
  grind

-- Two later signed means u,v meet the same old signed mean s.
theorem neighbor (s u v : Rat)
    (hs : -1 ≤ s) (ht : s ≤ 1)
    (hu : -1 ≤ u) (hu1 : u ≤ 1) (hv : -1 ≤ v) (hv1 : v ≤ 1) :
    1-u*v ≤ (1+s*u)+(1+s*v) := by
  have a := Rat.mul_nonneg (show 0 ≤ 1+s by grind)
    (Rat.mul_nonneg (show 0 ≤ 1+u by grind) (show 0 ≤ 1+v by grind))
  have b := Rat.mul_nonneg (show 0 ≤ 1-s by grind)
    (Rat.mul_nonneg (show 0 ≤ 1-u by grind) (show 0 ≤ 1-v by grind))
  grind

theorem range (u v : Rat)
    (hu : -1 ≤ u) (hu1 : u ≤ 1) (hv : -1 ≤ v) (hv1 : v ≤ 1) :
    0 ≤ 1-u*v ∧ 1-u*v ≤ 2 := by
  have a := Rat.mul_nonneg (show 0 ≤ 1+u by grind) (show 0 ≤ 1+v by grind)
  have b := Rat.mul_nonneg (show 0 ≤ 1-u by grind) (show 0 ≤ 1-v by grind)
  have c := Rat.mul_nonneg (show 0 ≤ 1-u by grind) (show 0 ≤ 1+v by grind)
  have d := Rat.mul_nonneg (show 0 ≤ 1+u by grind) (show 0 ≤ 1-v by grind)
  grind

theorem threshold (c g x : Rat) (hx : 0 ≤ x) (ht : x ≤ 2) :
    g*x - 2*max 0 (g-c) ≤ c*x := by
  by_cases h : c ≤ g
  · have k := Rat.mul_nonneg (show 0 ≤ g-c by grind) (show 0 ≤ 2-x by grind)
    simp only [Rat.max_def]
    split <;> grind
  · have k := Rat.mul_nonneg (show 0 ≤ c-g by grind) hx
    simp only [Rat.max_def]
    split <;> grind

theorem upper (x g h : Rat) (hl : -h ≤ x) (hr : x ≤ h) (hg : 0 ≤ g) :
    g*x*x ≤ g*h*h := by
  have a := Rat.mul_nonneg hg (Rat.mul_nonneg (show 0 ≤ h-x by grind)
    (show 0 ≤ h+x by grind))
  grind

#print axioms missing
#print axioms neighbor
#print axioms range
#print axioms threshold
#print axioms upper
end C90.Neighbors
