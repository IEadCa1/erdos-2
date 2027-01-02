import Std

/-! Rational inequalities for the independent rank and the two projections. -/
namespace ErdosTwo.Charges

-- The deep rank charge is A times the variation square. The border
-- contributes b times the unadjusted parity square.
theorem schur (A b k x y : Rat) (h : A < b)
    (hk : k*(b-A) = 4*A*b) :
    A*(x+2*y)^2 ≤ b*x^2 + k*y^2 := by
  have sq : 0 ≤ ((b-A)*x-2*A*y)^2 := by
    by_cases v : 0 ≤ (b-A)*x-2*A*y
    · have u := Rat.mul_nonneg v v
      grind
    · have m : 0 ≤ -((b-A)*x-2*A*y) := by grind
      have u := Rat.mul_nonneg m m
      grind
  have kk := congrArg (fun z : Rat => z*y*y) hk
  apply Classical.byContradiction
  intro bad
  have bad' : 0 < A*(x+2*y)^2 - b*x^2 - k*y^2 := by grind
  have m := Rat.mul_pos (show 0 < b-A by grind) bad'
  grind

theorem newNumbers :
    let t : Rat := (11/16)^2/4+(21/32)^2/8
    let b : Rat := (151/256)^2/4
    t=1409/8192 ∧ t/2<b ∧ (32126609/1052672)*(b-t/2)=4*(t/2)*b := by
  decide +kernel

-- One row in a Gram trace, with r the normalized squared row norm.
theorem diagonal (d f r : Rat) (hr : 0≤r) (ht : r≤1) :
    r*d+(1-r)*f ≤ max d f := by
  have x := Rat.mul_nonneg hr (show 0 ≤ max d f - d by grind)
  have y := Rat.mul_nonneg (show 0 ≤ 1-r by grind) (show 0 ≤ max d f - f by grind)
  grind

-- Possible marks lost at a pair of clipped vertices.
theorem clipProduct (A B a b c d : Rat)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (ha' : a ≤ A) (hb' : b ≤ B)
    :
    min A c * min B d - min a c * min b d ≤ A*B - a*b := by
  have u := Rat.mul_nonneg (show 0 ≤ A-min A c by grind)
      (show 0 ≤ min B d-min b d by grind)
  have v := Rat.mul_nonneg (show 0 ≤ A by grind)
      (show 0 ≤ B-b-(min B d-min b d) by grind)
  have r := Rat.mul_nonneg (show 0 ≤ b-min b d by grind)
      (show 0 ≤ min A c-min a c by grind)
  have t := Rat.mul_nonneg hb
      (show 0 ≤ A-a-(min A c-min a c) by grind)
  grind

theorem signedVacancy (Q C X e t r : Rat)
    (hx : X ≤ Q) (ht : 0 ≤ t) (hu : t ≤ 1)
    (he : C*t=max 0 (C-X)) :
    e*t ≤ max 0 (e-r*C) + r*(Q-X) + max 0 r * max 0 (C-Q) +
          max 0 (-r) * max 0 (Q-C) := by
  have one := Rat.mul_nonneg (show 0 ≤ 1-t by grind)
    (show 0 ≤ max 0 (e-r*C) by grind)
  have two := Rat.mul_nonneg ht
    (show 0 ≤ max 0 (e-r*C) - (e-r*C) by grind)
  have a : (e-r*C)*t ≤ max 0 (e-r*C) := by grind
  have pos := Rat.mul_nonneg (show 0 ≤ max 0 r by grind)
    (show 0 ≤ Q-X+max 0 (C-Q)-C*t by grind)
  have neg := Rat.mul_nonneg (show 0 ≤ max 0 (-r) by grind)
    (show 0 ≤ C*t+max 0 (Q-C)-(Q-X) by grind)
  have s := congrArg (fun z : Rat => z*(Q-X-C*t)) (show max 0 r-max 0 (-r)=r by grind)
  grind

theorem oldRow (q a h y u w : Rat) (hq : 0 ≤ q)
    (he : a+y=1) (hh : a*h ≤ a*y) (hu : 0 ≤ u) :
    u*q*a*h + w*q*y + u*q*y^2 ≤ (u+w)*q*y := by
  have x := Rat.mul_nonneg (Rat.mul_nonneg hu hq) (show 0 ≤ a*y-a*h by grind)
  have e := congrArg (fun z : Rat => u*q*z*y) he
  grind

theorem spreadSigns (a b r s : Bool) :
    (if a=b then (if r=s then 1 else 0) else 0 : Int) ≥
    (if r=s then 1 else 0) - (if a=b then 0 else 1) := by
  cases a <;> cases b <;> cases r <;> cases s <;> decide

end ErdosTwo.Charges
