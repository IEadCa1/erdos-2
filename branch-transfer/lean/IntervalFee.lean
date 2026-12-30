import Std

/-!
Local bounds for the four-part decomposition and for the interval
argument. Definitions of the actual measures and order are external.
-/
namespace C90.IntervalFee

theorem cutoffMax (v a b c t : Rat) :
    2*(v-a)+2*(a-b)+4*(b-c)+8*(c+t) = 2*v+2*b+4*c+8*t ∧
    4*(a-b)+4*(b-c)+8*(c+t)=4*a+4*c+8*t ∧
    8*(b-c)+8*(c+t)=8*b+8*t := by grind

theorem signBudget (a b c t r d : Rat)
    (s1 : 4*a+4*c+8*t ≤ r) (s2 : 8*b+8*t ≤ r) (s3 : 16*c+16*t ≤ r)
    (c0 : 0 ≤ c) (t0 : 0 ≤ t) (r0 : 5*r ≤ 4*d) :
    r + max (a+t) (max (2*(b+t)) (4*(c+t))) ≤ d := by
  simp only [Rat.max_def]
  grind

theorem erode (p r s x cost z : Rat)
    (h : cost+z*x ≤ r) (d : r ≤ p+s*x) :
    cost ≤ p+(s-z)*x := by grind

-- Contact pricing before the actual two sign laws are expanded.
theorem scaleContact (a b s t x y : Rat)
    (ha : -a≤s) (hb : s≤a) (hc : -b≤t) (hd : t≤b)
    (hx : x≤y) :
    x*(a*b+s*t) ≤ y*(a*b+s*t) := by
  have := Rat.mul_nonneg (show 0≤a-s by grind) (show 0≤b-t by grind)
  have := Rat.mul_nonneg (show 0≤a+s by grind) (show 0≤b+t by grind)
  have := Rat.mul_nonneg (show 0≤y-x by grind) (show 0≤a*b+s*t by grind)
  grind

theorem ends (u v w a r : Rat) (low : u ≤ w) (high : w ≤ v) (ha : 0 ≤ a) :
    a*w*w-r*w ≤ max (a*u*u-r*u) (a*v*v-r*v) := by
  by_cases h : a*(v+w) ≤ r
  · have m := Rat.mul_nonneg ha (show 0 ≤ v-u by grind)
    have := Rat.mul_nonneg (show 0≤r-a*(u+w) by grind) (show 0≤w-u by grind)
    grind
  · have := Rat.mul_nonneg (show 0≤a*(v+w)-r by grind) (show 0≤v-w by grind)
    grind

theorem quadraticFee (s w a r k h p u v d : Rat) (l : u ≤ w) (t : w ≤ v)
    (expense : h+w*r+p ≤ k) (form : d ≤ s+h+a*a*w*w) :
    d ≤ s+k-p+max (a*a*u*u-r*u) (a*a*v*v-r*v) := by
  have ha : 0 ≤ a*a := by
    by_cases hh : 0 ≤ a
    · exact Rat.mul_nonneg hh hh
    · have := Rat.mul_nonneg (show 0 ≤ -a by grind) (show 0 ≤ -a by grind)
      grind
  have := ends u v w (a*a) r l t ha
  grind

theorem common (a b z : Rat) (h : -1≤z) (g : z≤1) :
    a*z*z ≤ min a b*z*z + (a-min a b) := by
  have := Rat.mul_nonneg (show 0 ≤ 1-z by grind) (show 0 ≤ 1+z by grind)
  have := Rat.mul_nonneg (show 0 ≤ a-min a b by grind) (show 0 ≤ 1-z*z by grind)
  grind

#print axioms cutoffMax
#print axioms signBudget
#print axioms erode
#print axioms scaleContact
#print axioms ends
#print axioms quadraticFee
#print axioms common
end C90.IntervalFee
