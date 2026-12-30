import Std

/-! Local facts used in DENSITY.md, Sections 2--7.
The support and history enumerations are outside this file. -/
namespace C90.Density

-- Conditional on each tag the rates are exact, with powers cleared.
theorem split (l h r t : Rat) (hr : r=t*l+(1-t)*h) :
    (1-t)*h=r-t*l ∧ t*l+(1-t)*h=r := by grind

-- Enlarging a history produces at least one new copy for an old
-- eligible term. a' is the offer on that copy, b at the doubled rank.
theorem mark (a a' b : Rat) (h : a' ≤ a) (hb : b ≤ 1) :
    0 ≤ 1-a'+a-b ∧ 1-b ≤ 1-a'+a-b := by grind

-- On the non-affine part b/(1-x), the slope is bounded by c.
-- Here y≥x, b≤1-y and c(1-x)≥1.
theorem slope (b x y c : Rat) (hxy : x ≤ y) (hy : y ≤ 1)
    (hb : b ≤ 1-y) (hc : 1 ≤ c*(1-x)) :
    b*(y-x) ≤ c*(y-x)*(1-x)*(1-y) := by
  have v := Rat.mul_nonneg (show 0 ≤ c*(1-x)-1 by grind) (show 0 ≤ 1-y by grind)
  have a := Rat.mul_nonneg (show 0 ≤ c*(1-x)*(1-y)-b by grind) (show 0 ≤ y-x by grind)
  grind

theorem propagate (v r c b : Rat) (h : r ≤ c) (hb : 0 ≤ b) :
    v+r*b ≤ v+c*b := by
  have t := Rat.mul_nonneg (show 0 ≤ c-r by grind) hb
  grind

theorem repeated (a b x y : Rat) (h : x ≤ y) :
    min a b+x ≤ min (a+x) (b+y) := by
  simp only [Rat.min_def]
  split <;> split <;> grind

theorem hinge (old fresh u v : Rat) (hu : u ≤ fresh-old)
    (hv : v ≤ fresh) (he : old ≤ fresh) :
    max 0 (min u v) ≤ max 0 fresh - max 0 old := by
  simp only [Rat.min_def, Rat.max_def]
  split <;> split <;> split <;> grind

-- Numerator of the two claims against one old even deficit.
theorem present (a z m t : Rat) (ha : z ≤ a) (hz : 0 ≤ z)
    (hm : 0 ≤ m) (ht : m ≤ t) :
    (a-z)*m*(1+m) ≤ a*m*(1+t) := by
  have r := Rat.mul_nonneg (show 0 ≤ a by grind) (show 0 ≤ t-m by grind)
  have h := Rat.mul_nonneg hz (show 0 ≤ 1+m by grind)
  have s := Rat.mul_nonneg hm (show 0 ≤ a*(1+t)-(a-z)*(1+m) by grind)
  grind

theorem missing (a z m t : Rat) (ha : z ≤ a) (ht : m ≤ t) :
    z*(1+t)+(a-z)*m ≤ a*(1+t) := by
  have h := Rat.mul_nonneg (show 0 ≤ a-z by grind) (show 0 ≤ 1+t-m by grind)
  grind

#print axioms split
#print axioms mark
#print axioms slope
#print axioms propagate
#print axioms repeated
#print axioms hinge
#print axioms present
#print axioms missing
end C90.Density
