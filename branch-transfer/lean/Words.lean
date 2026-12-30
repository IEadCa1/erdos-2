import Std

/-! Local inequalities for deterministic binary words. The sections on
permutation, independent flips, and averaging over laws are in TRIPLES.md.
No global result about covering systems is assumed or asserted here. -/

namespace C90.Words

def g (p x y : Nat) : Int :=
  if x % p = y % p then
    if x % (2*p) = y % (2*p) then 1 else -1
  else 0

-- Edges in order 12, 13, 14, 23, 24, 34.
def four (a b c d : Nat) : Prop :=
  let i := g 1 a b
  let j := g 1 a c
  let k := g 1 a d
  let l := g 1 b c
  let m := g 1 b d
  let n := g 1 c d
  let u := g 2 a b
  let v := g 2 a c
  let w := g 2 a d
  let x := g 2 b c
  let y := g 2 b d
  let z := g 2 c d
  0 ≤ 4+i-k-l+n-2*u+2*v+2*y+2*z ∧
  0 ≤ 4-i+j+k+n+2*u-2*v+2*w-2*x+2*y ∧
  0 ≤ 6-i-j+m+n-2*u-2*v-4*w+2*x+4*y+4*z ∧
  0 ≤ 4+i-j+k-l+m-n-2*u-2*v-2*w+2*x+2*y+2*z

instance (a b c d : Nat) : Decidable (four a b c d) := by
  unfold four
  infer_instance

-- The indicated pair is 12. All choices follow by permutation.
def three (a b c : Nat) (s t : Bool) : Prop :=
  let x : Int := if s then 1 else -1
  let y : Int := if t then 1 else -1
  0 ≤ 5 - g 1 a b + g 1 a c + g 1 b c +
    2*(g 2 a b - g 2 a c - g 2 b c) +
    4*(x*g 4 a b + y*g 4 a c + x*y*g 4 b c)

instance (a b c : Nat) (s t : Bool) : Decidable (three a b c s t) := by
  unfold three
  infer_instance

set_option maxHeartbeats 4000000 in
set_option maxRecDepth 65536 in
theorem modFour : ∀ a b c d : Fin 4, four a.val b.val c.val d.val := by
  decide

set_option maxHeartbeats 8000000 in
set_option maxRecDepth 65536 in
theorem modEight :
    ∀ a b c : Fin 8, ∀ s t : Bool, three a.val b.val c.val s t := by
  decide

-- The missing inequality rejects the proposed quartet even though
-- each of its three-word restrictions has a realization.
theorem exampleGap : (4 + 0 - 1 - 1 + 0 - 1 - 1 - 1 - 1 : Int) = -2 := by
  decide

#print axioms modFour
#print axioms modEight
#print axioms exampleGap
end C90.Words
