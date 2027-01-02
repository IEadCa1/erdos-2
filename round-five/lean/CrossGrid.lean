import Std

/-!
Local certificates for the quadratic marginal cut.
All denominators cleared in the small and large cell comparisons.
-/
namespace ErdosTwo.CrossGrid

theorem square (x : Rat) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact Rat.mul_nonneg h h
  · have a := Rat.mul_nonneg (show 0 ≤ -x by grind) (show 0 ≤ -x by grind)
    grind

-- Put y=(2t+1)v and x=u(1+t-v).
theorem small (t x y : Rat) (ht : 0 ≤ t) :
    (1+t)^2*x*y ≤ (t*y+x)*(y+t*x) := by
  have h := Rat.mul_nonneg ht (square (x-y))
  grind

theorem large (t u v : Rat) (ht : 0 < t)
    (h : u ≤ 1) (hv : 1 ≤ 2*v) (hh : v ≤ 1) :
    let a := 2*t+1
    let d := 1+t
    let D := a*v+t*(d-v)*u
    D*(d*(t+v)) ≤ (a*d*v)^2 := by
  let a := 2*t+1
  let d := 1+t
  let D := a*v+t*(d-v)*u
  have h1 := Rat.mul_nonneg (show 0 ≤ t by grind) (show 0 ≤ 2*v-1 by grind)
  have h2 := Rat.mul_nonneg (show 0 ≤ d by grind) (show 0 ≤ a*v-(t+v) by grind)
  have h3 := Rat.mul_nonneg (Rat.mul_nonneg (show 0 ≤ t by grind)
    (show 0 ≤ d-v by grind)) (show 0 ≤ 1-u by grind)
  have le1 : D ≤ d*(t+v) := by grind
  have le2 : d*(t+v) ≤ a*d*v := by grind
  have h0 := Rat.mul_nonneg (show 0 ≤ d by grind) (show 0 ≤ t+v by grind)
  have h4 := Rat.mul_nonneg (show 0 ≤ d*(t+v)-D by grind) h0
  have h5 := Rat.mul_nonneg (show 0 ≤ a*d*v-d*(t+v) by grind)
    (show 0 ≤ a*d*v+d*(t+v) by grind)
  grind

theorem oneLarge (t v : Rat) :
    t*v*(2*t+1)*(1+t) - t*(t+v) + t^2*(2*t+1)*(1-v)
       = 2*t^2*(t+v) := by
  grind

theorem cauchyStep (a b x y : Rat) :
    2*(a*x)*(b*y) ≤ (a*y)^2+(b*x)^2 := by
  have := square (a*y-b*x)
  grind

theorem values :
    (3:Rat)/4+2/3-6/5 = 13/60 ∧
    (3:Rat)^2/24 - 3*(13/60)/2 = 1/20 ∧
    (3:Rat)^2/24 - 3*(5/24)/2 = 1/16 ∧
    ((6:Rat)*5^2-15*5+3)/144 = 13/24 := by
  decide +kernel

-- Correcting the integer energy when five laws cannot be superposed at cost zero.
theorem fiveRows (flat split unhit : Nat)
    (h : flat+split=5) (hu : unhit+split ≥ 4)
    (need : 2*unhit ≤ flat) : 3 ≤ split := by
  omega

end ErdosTwo.CrossGrid

namespace ErdosTwo.FourLaws

structure Row where
  x : Nat
  y : Nat
  z : Nat

def rows : List Row :=
  [⟨3,0,0⟩,⟨0,3,0⟩,⟨0,0,3⟩,
   ⟨2,1,0⟩,⟨2,0,1⟩,⟨1,2,0⟩,⟨0,2,1⟩,⟨1,0,2⟩,⟨0,1,2⟩,
   ⟨1,1,1⟩]

def count (r : Row) : Nat :=
  min r.x 1 + min r.y 1 + min r.z 1 - 1

def dot (p q : Row) := p.x*q.x + p.y*q.y + p.z*q.z

def U (a b : Row) := count a + count b

def price (a b c d : Row) :=
  30*dot a b + 11*dot c d + 15*(dot a c+dot a d+dot b c+dot b d)

def good (a b c d : Row) :=
  let u := U a b
  let v := U c d
  let p := price a b c d
  decide (99+36*u+12*v ≤ p ∧
    (111+36*u+12*v ≤ p ∨ 93+42*u+15*v ≤ p))

set_option maxHeartbeats 6000000 in
theorem localTable :
    (rows.all fun a => rows.all fun b =>
       rows.all fun c => rows.all fun d => good a b c d) = true := by
  decide +kernel

structure Stripe where
  a : Row
  b : Row
  c : Row
  d : Row
  ha : a ∈ rows
  hb : b ∈ rows
  hc : c ∈ rows
  hd : d ∈ rows

def stripeFee (s : Stripe) := price s.a s.b s.c s.d
def left (s : Stripe) := U s.a s.b
def right (s : Stripe) := U s.c s.d
def base (s : Stripe) := 99+36*left s+12*right s
def full (s : Stripe) := 93+42*left s+15*right s

theorem rowChecks (s : Stripe) :
    base s ≤ stripeFee s ∧
    (base s+12 ≤ stripeFee s ∨ full s ≤ stripeFee s) := by
  have a := List.all_eq_true.mp localTable _ s.ha
  have b := List.all_eq_true.mp a _ s.hb
  have c := List.all_eq_true.mp b _ s.hc
  have d := List.all_eq_true.mp c _ s.hd
  have e := of_decide_eq_true d
  unfold base stripeFee full left right
  omega

set_option maxHeartbeats 3500000 in
theorem sharpSharedPair (u v w z : Stripe)
    (l : left u + left v + left w + left z = 4)
    (r : right u + right v + right w + right z = 4) :
    600 ≤ stripeFee u + stripeFee v + stripeFee w + stripeFee z := by
  have a := rowChecks u
  have b := rowChecks v
  have c := rowChecks w
  have d := rowChecks z
  have s : base u + base v + base w + base z = 588 := by unfold base; omega
  have q : full u + full v + full w + full z = 600 := by unfold full; omega
  clear l r
  omega

end ErdosTwo.FourLaws
