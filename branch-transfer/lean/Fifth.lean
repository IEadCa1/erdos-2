import Std

/-!
Pointwise and averaged inequalities at prime 5.
All variables denote rational numbers. Statements about cylinder measures,
the comparison at previous axes and the numerical work are separate.
-/

namespace C90.Fifth

-- Subtracting a payment on the two parities. In a deficiency term the
-- probability of a present old word is a, and the later word is full.
theorem parity (u v m a : Rat) :
    m*(a+u)*(1+v)/2 - m*(a-u)*(1-v)/2 = m*(u+a*v) := by
  grind

theorem absent (v m a : Rat) (hm : 0 ≤ m) (ha : a ≤ 1)
    (h1 : -1 ≤ v) (h2 : v ≤ 1) :
    -(m*(1-a)) ≤ m*(a*v-v) ∧ m*(a*v-v) ≤ m*(1-a) := by
  have t := Rat.mul_nonneg hm (show 0 ≤ 1-a by grind)
  have e := Rat.mul_nonneg t (show 0 ≤ 1-v by grind)
  have f := Rat.mul_nonneg t (show 0 ≤ 1+v by grind)
  grind

-- Expand the four odd supports with the conditional 5-miss and hit prices.
theorem collect (u v y g r j b c : Rat) :
    ((3*(5*r/4-j/4)-c)/2)*(2/3)*(4/5)*u + c*(4/5)*(u/3+v) +
    ((3*j-b)/2)*(2/3)*(u/5+y) + b*(u/15+v/5+y/3+g) =
      r*u+(4*c/5+b/5)*v+j*y+b*g := by
  grind

-- Compare the actual and nested increases before and after inserting 3.
theorem marginal (y v r w : Rat) (h : w ≤ r) :
    w-v ≤ (r-y)+(y-v) := by grind

-- The first bound is the chord estimate integrated in the 3-coordinate.
theorem localSaving (d r a h y e j : Rat)
    (h1 : h ≤ d) (h2 : h ≤ r-a/3-j) (he : 0 ≤ e) (hle : e ≤ y) :
    h*y ≤ d*y+(r-d-a/3-j)*e := by
  have u := Rat.mul_nonneg (show 0 ≤ d-h by grind) (show 0 ≤ y-e by grind)
  have v := Rat.mul_nonneg (show 0 ≤ r-a/3-j-h by grind) he
  grind

theorem affineLower (d b r : Rat) (hr : r ≤ b) (hd : d ≤ b) :
    b*(2*d/3 - (b-r)) ≤ d*(r-b/3) := by
  have h := Rat.mul_nonneg (show 0 ≤ b-d by grind) (show 0 ≤ b-r by grind)
  grind

#print axioms parity
#print axioms absent
#print axioms collect
#print axioms marginal
#print axioms localSaving
#print axioms affineLower


-- G is the nested gain involving 3, v is its real counterpart.
-- Here e is the rearrangement error on deleting all columns at 3.
theorem realGain (b l d g v e : Rat)
    (hb : d ≤ b) (hl : l ≤ b) (hg : 0 ≤ g)
    (hv : 0 ≤ v) (hv' : v ≤ g+e) :
    -(max 0 (l-d))*e ≤ (b-d)*g-(l-d)*v := by
  by_cases h : 0 ≤ l-d
  · have a := Rat.mul_nonneg (show 0 ≤ b-l by grind) hg
    have c := Rat.mul_nonneg h (show 0 ≤ g+e-v by grind)
    simp only [Rat.max_def]
    split <;> grind
  · have a := Rat.mul_nonneg (show 0 ≤ b-d by grind) hg
    have c := Rat.mul_nonneg (show 0 ≤ d-l by grind) hv
    simp only [Rat.max_def]
    split <;> grind

-- The straight-line upper bound on the positive part, after clearing b.
theorem chord (b l d x : Rat) (hd : 0 ≤ d) (hdb : d ≤ b)
    (hx : 0 ≤ x) (hxb : x ≤ b) (hl : l ≤ x) :
    b * max 0 (l-d) ≤ (b-d)*x := by
  have a := Rat.mul_nonneg (show 0 ≤ b-d by grind) hx
  have c := Rat.mul_nonneg hd (show 0 ≤ b-x by grind)
  have h := Rat.mul_nonneg (show 0 ≤ b by grind) (show 0 ≤ x-l by grind)
  simp only [Rat.max_def]
  split <;> grind

-- After the complementary arrangement, take the worse of the two endpoints.
theorem endpoint (a b h y e : Rat)
    (ha : h ≤ a) (hb : h ≤ b) (he : 0 ≤ e) (hle : e ≤ y) :
    h*y ≤ a*y+(b-a)*e := by
  have u := Rat.mul_nonneg (show 0 ≤ a-h by grind) (show 0 ≤ y-e by grind)
  have v := Rat.mul_nonneg (show 0 ≤ b-h by grind) he
  grind

-- A chord bound on the loss at a binary cell.  b is the available
-- headroom before subtracting a nonnegative load x.
theorem clipping (b d u x : Rat)
    (hd : 0 ≤ d) (hu : u ≤ b-d) :
    (b-u)*(d-min d (max 0 (b-x))) ≤ d*max 0 (x-u) := by
  by_cases h : x ≤ b
  · have a := Rat.mul_nonneg (show 0 ≤ b-d-u by grind) (show 0 ≤ b-x by grind)
    by_cases k : u ≤ x
    · have c := Rat.mul_nonneg hd (show 0 ≤ x-u by grind)
      simp only [Rat.max_def, Rat.min_def]
      repeat' split
      all_goals grind
    · simp only [Rat.max_def, Rat.min_def]
      repeat' split
      all_goals grind
  · have c := Rat.mul_nonneg hd (show 0 ≤ x-b by grind)
    simp only [Rat.max_def, Rat.min_def]
    repeat' split
    all_goals grind

-- The part depending on actual assignments is allocated after the scalar.
theorem split (d w z : Rat) (hd : 0 ≤ d) (hw : 0 ≤ w) :
    min (d+w) (max 0 z) =
      min d (max 0 z) + min w (max 0 (z-d)) := by
  grind

-- w is the supported assignment sum, a is its fixed upper bound.
theorem retain (a w z : Rat) (hw : 0 ≤ w) (h : w ≤ a) :
    w*min a (max 0 z) ≤ a*min w (max 0 z) := by
  by_cases hz : 0 ≤ z
  · have u := Rat.mul_nonneg (show 0 ≤ a-w by grind) hz
    by_cases h' : z ≤ a
    · have v := Rat.mul_nonneg hw (show 0 ≤ a-z by grind)
      simp only [Rat.max_def, Rat.min_def]
      repeat' split
      all_goals grind
    · simp only [Rat.max_def, Rat.min_def]
      repeat' split
      all_goals grind
  · simp only [Rat.max_def, Rat.min_def]
    repeat' split
    all_goals grind

theorem reprice (j t x y b : Rat) :
    j*x+t*y-(3/2)*b*(x-y/4)=(j-3*b/2)*x+(t+3*b/8)*y := by grind

-- The assigned mass is q-l.  The scalar and deficit adjustments must agree.
theorem deficit (c q l a : Rat) : c*l + a*(q-l) = a*q+(c-a)*l := by grind

#print axioms realGain
#print axioms chord
#print axioms endpoint
#print axioms clipping
#print axioms split
#print axioms retain
#print axioms reprice
#print axioms deficit
end C90.Fifth
