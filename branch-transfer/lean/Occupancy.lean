import Std

/-!
Local algebra for the quadratic reserve. All numbers are rational.
The first assignment and the directional price order are separate
mathematical steps in OCCUPANCY.md.
-/

namespace C90.Occupancy

theorem square (t : Rat) : 0 ≤ t*t := by
  by_cases p : 0 ≤ t
  · exact Rat.mul_nonneg p p
  · have h : 0 ≤ -t := by grind
    have z := Rat.mul_nonneg h h
    grind

-- a is the assigned fraction. Earlier exposure is at most 1-a on a
-- present target. An absent target has a=0 and needs no exposure test.
theorem row (a h c b : Rat) (ha : 0 ≤ a) (hc : b ≤ c)
    (exposure : h ≤ 1-a ∨ a=0) :
    (c-b)*a*h + b*(1-a) + (c-b)*(1-a)^2 ≤ c*(1-a) := by
  rcases exposure with hp|hp
  · have z := Rat.mul_nonneg (Rat.mul_nonneg (show 0 ≤ c-b by grind) ha)
      (show 0 ≤ 1-a-h by grind)
    grind
  · subst a; grind

-- Weighted mean-square bound as a supporting line, no division by a
-- zero-mass group. Summing at y equal to the weighted mean gives Jensen.
theorem average (u y w : Rat) (hw : 0 ≤ w) :
    w*(2*y*u-y*y) ≤ w*u*u := by
  have z := Rat.mul_nonneg hw (square (u-y))
  grind

theorem diagonal (a d : Rat) : d-d*a^2 = 2*d*(1-a)-d*(1-a)^2 := by grind

theorem interpolate (b c x r v : Rat) :
    (b+v*r)*x+(c-b-v*r)*x^2 = b*x+(c-b)*x^2+v*r*x*(1-x) := by
  grind

theorem loss (s d c v r p y : Rat) :
    -(s+d)*y-(c-d)*y^2+v*p*(1-y)-v*r*y*(1-y) =
    v*p+(-s-d-v*(p+r))*y-(c-d-v*r)*y^2 := by grind

-- The endpoint or vertex formula controls a quadratic on [0,1].
theorem stationary (b l y : Rat) :
    4*b*(l*y-b*y^2) ≤ l*l := by
  have z := square (l-2*b*y)
  grind

theorem negative (b l y : Rat) (h : b ≤ 0) (hy : 0 ≤ y) (hz : y ≤ 1) :
    l*y-b*y^2 ≤ max 0 (l-b) := by
  have a := Rat.mul_nonneg (show 0 ≤ -b by grind)
    (Rat.mul_nonneg hy (show 0 ≤ 1-y by grind))
  by_cases hm : l ≤ b
  · have r := Rat.mul_nonneg hy (show 0 ≤ b-l by grind)
    grind
  · have r := Rat.mul_nonneg (show 0 ≤ 1-y by grind) (show 0 ≤ l-b by grind)
    grind

theorem left (b l y : Rat) (hb : 0 ≤ b) (hl : l ≤ 0) (hy : 0 ≤ y) :
    l*y-b*y^2 ≤ 0 := by
  have z := Rat.mul_nonneg hb (square y)
  have r := Rat.mul_nonneg hy (show 0 ≤ -l by grind)
  grind

theorem right (b l y : Rat) (hb : 0 ≤ b) (hl : 2*b ≤ l) (hy : y ≤ 1) :
    l*y-b*y^2 ≤ l-b := by
  have z := Rat.mul_nonneg hb (square (1-y))
  have r := Rat.mul_nonneg (show 0 ≤ 1-y by grind) (show 0 ≤ l-2*b by grind)
  grind

#print axioms square
#print axioms row
#print axioms average
#print axioms diagonal
#print axioms interpolate
#print axioms loss
#print axioms stationary
#print axioms negative
#print axioms left
#print axioms right
end C90.Occupancy
