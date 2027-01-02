import Std

/-!
The backward endpoint inequality in ADAPTIVE.md and local arithmetic
of the two-prime separation. Values for the recurrence are excesses
over one. A scaled sum uses one decision for all its summands.
-/
namespace ErdosTwo.Adaptive

inductive Expression where
  | terminal (x : Rat)
  | together (x y : Expression)
  | scale (lo hi chosen : Rat) (child : Expression)

def Expression.valid : Expression → Prop
  | .terminal _ => True
  | .together x y => x.valid ∧ y.valid
  | .scale l h r x => 0 ≤ l ∧ l ≤ r ∧ r ≤ h ∧ x.valid

def Expression.cost : Expression → Rat
  | .terminal x => x
  | .together x y => x.cost + y.cost
  | .scale _ _ r x => r * x.cost

def Expression.bound : Expression → Rat
  | .terminal x => x
  | .together x y => x.bound + y.bound
  | .scale l h _ x => min (l*x.bound) (h*x.bound)

theorem scaledMin (l h r a b : Rat) (hl : 0 ≤ l) (ha : l ≤ r)
    (hb : r ≤ h) (hp : a ≤ b) : min (l*a) (h*a) ≤ r*b := by
  have e := Rat.mul_nonneg (show 0 ≤ r by grind) (show 0 ≤ b-a by grind)
  by_cases g : 0 ≤ a
  · have k := Rat.mul_nonneg (show 0 ≤ r-l by grind) g
    grind
  · have k := Rat.mul_nonneg (show 0 ≤ h-r by grind) (show 0 ≤ -a by grind)
    grind

theorem weakDual (x : Expression) (ok : x.valid) : x.bound ≤ x.cost := by
  induction x with
  | terminal x => exact Rat.le_refl
  | together x y hx hy =>
    have m := hx ok.1
    have n := hy ok.2
    simp only [Expression.cost, Expression.bound]
    grind
  | scale l h r x hx =>
    exact scaledMin l h r _ _ ok.1 ok.2.1 ok.2.2.1 (hx ok.2.2.2)

-- The local cost at a surviving q-digit count l, multiplied by 195.
def fee (l : Nat) : Int :=
  match l with
  | 0 => 0
  | 1 => 285
  | 2 => 90
  | 3 => -245
  | 4 => -525
  | 5 => -693
  | 6 => -805
  | _ => -885

def actual (l : Nat) : Rat :=
  if l = 0 then 0 else
  (32/13 - (l : Rat)) * (if l ≤ 2 then 1 else min (7/3) (7 / (l : Rat)))

theorem feeTable : ∀ l : Fin 8, (fee l.val : Rat) = 195 * actual l.val := by
  decide +kernel

theorem lightBound : ∀ a b : Fin 8, 5 ≤ a.val + b.val →
    fee a.val + fee b.val ≤ -155 := by
  decide

theorem heavyBound : ∀ a : Fin 8, 1 ≤ a.val → fee a.val ≤ 285 := by
  decide

theorem countConstraint (a b x y : Nat) (joint : x+y ≤ 9)
    (left : 7 ≤ a+x) (right : 7 ≤ b+y) : 5 ≤ a+b := by
  omega

theorem extraLight (g : Int) (h : 3 ≤ g) :
    6*(32*g - 13*(7*g-9)) ≤ -155 := by omega

theorem extraHeavy (g : Int) (h : 2 ≤ g) :
    32*g - 13*(7*g-6) ≤ 19 := by omega

theorem chooseTwo (a b c d : Int) (h : a+b+c+d = 6) :
    4 ≤ a+b ∨ 4 ≤ a+c ∨ 4 ≤ a+d ∨ 4 ≤ b+c ∨ 4 ≤ b+d ∨ 4 ≤ c+d := by
  omega

-- At fixed q-only placement, the full-label columns each give their
-- conditional share to a designated light child in a selected root.
theorem dualPair (u v : Rat) (hu : u ≤ 7/3) (hv : 1 ≤ v) :
    (-21/52)*u + (6/13)*v ≥ -25/52 ∧
    (-7/13)*u + (6/13)*v ≥ -31/39 := by grind

theorem freeWeight (a b h : Rat) (ha : a ≤ 5/2) (hb : b ≤ 5/2)
    (hh : 1 ≤ h) : 1+((-25/52)*(a+b)+(19/13)*h)/105 ≥ 773/780 := by grind

theorem sharedFirst (a : Rat) (ha : 1 ≤ a) :
    1+((-25/52)*2+19/13)*a/105 ≥ 211/210 := by grind

theorem sharedSecond (a b h s : Rat) (ha : 1 ≤ a) (hb : 1 ≤ b)
    (hh : 1 ≤ h) (hs : 1 ≤ s) :
    1+s*((3/52)*(a+b)+(19/13)*h)/105 ≥ 2771/2730 := by
  have u := Rat.mul_nonneg (show 0 ≤ s-1 by grind)
      (show 0 ≤ (3/52)*(a+b)+(19/13)*h by grind)
  grind

theorem oneLight (a b c : Rat) (ha : a ≤ 5/2) (hb : 1 ≤ b) (hc : 1 ≤ c) :
    1+((-31/39)*a+(19/13)*(b+c))/105 ≥ 211/210 := by grind

theorem oneLightShared (a s : Rat) (ha : a ≤ 5/2) (hs : 1 ≤ s) :
    1+s*(-a/13+38/13)/105 ≥ 2771/2730 := by
  have u := Rat.mul_nonneg (show 0 ≤ s-1 by grind)
      (show 0 ≤ -a/13+38/13 by grind)
  grind

theorem selectedUpper (k : Rat) (hk : 4 ≤ k) :
    1+(k*(-155/78)+(6-k)*(19/13)+(7/13)*(5/2)*(7/3))/210 ≤ 773/780 := by
  grind

theorem uniformUpper :
    (1 : Rat)+(6*(-155/78+19/13)+(7/13)*(5/2)*(7/3))/420 = 32759/32760 := by
  grind

end ErdosTwo.Adaptive
