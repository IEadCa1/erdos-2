import Std

/-!
Local algebra for simultaneous trit links in INHERITANCE.md. The witnesses
p, q, r below are parents attaining the three maxima, one per color.
The global graph induction and CRT monotonicity are separate arguments.
-/
namespace C90.Inheritance

structure Parent where
  rate : Rat
  x : Rat
  y : Rat
  z : Rat
  nonneg : 0 ≤ rate
  hx : 0 ≤ x
  hy : 0 ≤ y
  hz : 0 ≤ z
  total : x+y+z ≤ 1
  deriving DecidableEq

def used (p q r : Parent) :=
  p.rate + (if p=q then 0 else q.rate) +
  (if p=r ∨ q=r then 0 else r.rate)

private theorem entries (p : Parent) :
    0 ≤ p.rate*p.x ∧ 0 ≤ p.rate*p.y ∧ 0 ≤ p.rate*p.z ∧
    p.rate*p.x+p.rate*p.y+p.rate*p.z ≤ p.rate := by
  have a:=Rat.mul_nonneg p.nonneg p.hx
  have b:=Rat.mul_nonneg p.nonneg p.hy
  have c:=Rat.mul_nonneg p.nonneg p.hz
  have t:=p.total
  have d:=Rat.mul_nonneg p.nonneg (show 0≤1-(p.x+p.y+p.z) by grind)
  grind

theorem threeMaxima (p q r : Parent) (budget : used p q r ≤ 1) :
    p.rate*p.x+q.rate*q.y+r.rate*r.z ≤ 1 := by
  have a:=entries p
  have b:=entries q
  have c:=entries r
  unfold used at budget
  by_cases h : p=q
  · subst q
    by_cases k : p=r
    · subst r
      simp only [ite_true,or_self] at budget
      grind
    · simp only [k, or_self, ite_false] at budget
      grind
  · rw [ite_eq_right h] at budget
    by_cases k : p=r
    · subst r
      rw [ite_eq_left (Or.inl rfl)] at budget
      grind
    · by_cases v : q=r
      · subst r
        rw [ite_eq_left (Or.inr rfl)] at budget
        grind
      · rw [ite_eq_right (by grind)] at budget
        grind

-- Fill any target between the sum of the lower and upper masses.
theorem fill (a b c u v w h : Rat)
    (ha : a≤u) (hb : b≤v) (hc : c≤w)
    (lo : a+b+c≤h) (hi : h≤u+v+w) :
    ∃ x y z : Rat, a≤x ∧ x≤u ∧ b≤y ∧ y≤v ∧ c≤z ∧ z≤w ∧ x+y+z=h := by
  let x := min u (h-b-c)
  let y := min v (h-x-c)
  refine ⟨x,y,h-x-y,?_⟩
  unfold y x
  grind

theorem commonScale (x y r a : Rat) (hp : 0≤a)
    (h : r*y≤x) : r*(a*y)≤a*x := by
  have z:=Rat.mul_nonneg hp (show 0≤x-r*y by grind)
  grind

theorem vacancyPair (a b z : Rat) (ha : 0≤a) (hb : 0≤b)
    (ua : a≤1) (ub : b≤1) (h : 0≤a*b+2*z) :
    0≤1-((1-a)+(1-b))/2+2*z := by
  have u:=Rat.mul_nonneg ha (show 0≤1-b by grind)
  have v:=Rat.mul_nonneg hb (show 0≤1-a by grind)
  grind

-- Use the full inequality at the third point and half a unit when absent.
theorem vacancyTriangle (t ab ac bc : Rat)
    (h0 : 0≤t) (h1 : t≤1) (pair : 0≤1+2*ab)
    (tri : 0≤1+ab-ac-bc) :
    0≤1-t/2+ab-(1-t)*ac-(1-t)*bc := by
  have a:=Rat.mul_nonneg h0 pair
  have b:=Rat.mul_nonneg (show 0≤1-t by grind) tri
  grind

theorem link (r s t : Rat) (hr : 0≤r)
    (hs : 0≤s) (ht : 0≤t) (ut : t≤1) (h : s≤1-r+r*t) :
    (1-r-s+r*t)*(1-r-s+r*t) ≤
                (1-r)*(1-r)-(1-r)*s+(2*r-r*r)*t := by
  have a:=Rat.mul_nonneg hs (show 0≤1-r+r*t-s by grind)
  have b:=Rat.mul_nonneg hs (Rat.mul_nonneg hr ht)
  have c:=Rat.mul_nonneg (Rat.mul_nonneg hr hr)
    (Rat.mul_nonneg ht (show 0≤1-t by grind))
  grind

-- The third law here is filled uniformly. The displayed variables
-- are the unfilled nonnegative residual and the filled partner.
def inner (x y z u v w : Rat) :=
  (3*(x*u+y*v+z*w)-(x+y+z)*(u+v+w))/2

theorem residual (x y z u v w : Rat) (hx : 0≤x) (hy : 0≤y)
    (hz : 0≤z) (hu : 0≤u) (hv : 0≤v) (hw : 0≤w)
    (full : u+v+w=1) : 0≤x+y+z+2*inner x y z u v w := by
  have a:=Rat.mul_nonneg hx hu
  have b:=Rat.mul_nonneg hy hv
  have c:=Rat.mul_nonneg hz hw
  unfold inner
  rw [full]
  grind

#print axioms threeMaxima
#print axioms fill
#print axioms commonScale
#print axioms vacancyPair
#print axioms vacancyTriangle
#print axioms link
#print axioms residual
end C90.Inheritance
