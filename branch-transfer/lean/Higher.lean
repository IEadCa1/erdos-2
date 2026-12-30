import Std

/-!
The scalar part of HIGHER.md. The existence of the marked copies in
the completed comparison and the independence of CRT digits are separate
mathematical arguments.
-/
namespace C90.Higher

theorem markPrice (base price gain : Rat)
    (hb : 0 ≤ base) (hp : price ≤ gain) :
    base*price ≤ base*gain := by
  have h := Rat.mul_nonneg hb (show 0 ≤ gain-price by grind)
  grind

-- A finite sum of activations at depths 1 to n, with the power
-- denominator cleared. The missing last unit tends to zero after scaling.
def geom (q : Nat) : Nat → Nat
  | 0 => 0
  | n+1 => q * geom q n + 1

theorem finite_sum (q n : Nat) :
    q * geom q n + 1 = q ^ n + geom q n := by
  induction n with
  | zero => simp [geom]
  | succ n h =>
    have h' := congrArg (fun z => q * z) h
    simp only [geom, Nat.pow_succ]
    grind

theorem binary_sum (n : Nat) : geom 2 (n+1) + 1 = 2 ^ (n+1) := by
  have h := finite_sum 2 (n+1)
  omega

theorem debit (w x t c q l d : Rat)
    (hx : 0 ≤ x) (hl : 0 ≤ l) (hq : q ≤ x + l)
    (hd : 0 ≤ d) (hw : d ≤ w) (ht : d ≤ t*c) :
    d*q - t*c*l ≤ w*x := by
  have a := Rat.mul_nonneg hx (show 0 ≤ w-d by grind)
  have b := Rat.mul_nonneg hl (show 0 ≤ t*c-d by grind)
  have e := Rat.mul_nonneg hd (show 0 ≤ x+l-q by grind)
  grind

theorem integrated (v h b d w x : Rat) (hd : 0 ≤ d)
    (hw : 0 ≤ w) (hx : 0 ≤ x) (ha : 2*b ≤ v) (hh : b ≤ h) :
    2*d*b + w*x*b ≤ d*v + w*x*h := by
  have h₁ := Rat.mul_nonneg hd (show 0 ≤ v-2*b by grind)
  have h₂ := Rat.mul_nonneg (Rat.mul_nonneg hw hx) (show 0 ≤ h-b by grind)
  grind

#print axioms markPrice
#print axioms finite_sum
#print axioms binary_sum
#print axioms debit
#print axioms integrated
end C90.Higher
