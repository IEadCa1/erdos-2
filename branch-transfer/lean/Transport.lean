import Std

/-!
The local clipping and transport inequalities. In `weighted`, u is the
shallow part, z includes the unassigned surplus, and e is the sum owed to
the children. The trees and conditional expectations are outside this file.
-/

namespace C90.Transport

theorem plain (w z f g e b : Rat)
    (hz : 0 ≤ z) (hle : z ≤ w) (hb : 0 ≤ b) (hb1 : b ≤ 1)
    (hf : f ≤ b*w) (he : 0 ≤ e) (hg : f-e ≤ g) :
    z + f - b*z - e ≤ min w (z+g) := by
  have h := Rat.mul_nonneg (show 0 ≤ 1-b by grind) (show 0 ≤ w-z by grind)
  have k := Rat.mul_nonneg hb hz
  simp only [Rat.min_def]
  split <;> grind

theorem weighted (w z u A d g e b a : Rat)
    (hz : 0 ≤ z) (hz1 : z ≤ w) (hu : u ≤ z) (hu1 : u ≤ A)
    (hb : 0 ≤ b) (ha : b ≤ a) (ha1 : a ≤ 1)
    (hd : d ≤ b*w + (1-a)*(w-A)) (he : 0 ≤ e) (hg : d-e ≤ g) :
    d + (1-a)*u + (a-b)*z - e ≤ min w (z+g) := by
  have h := Rat.mul_nonneg (show 0 ≤ 1-a by grind) (show 0 ≤ A-u by grind)
  have k := Rat.mul_nonneg (show 0 ≤ a-b by grind) (show 0 ≤ w-z by grind)
  have l := Rat.mul_nonneg (show 0 ≤ 1-a by grind) (show 0 ≤ z-u by grind)
  have m := Rat.mul_nonneg hb hz
  simp only [Rat.min_def]
  split <;> grind

theorem oneEdge (a b p y z e : Rat)
    (hb : b*p ≤ a) (hz : 0 ≤ z)
    (link : y ≤ p*z) (he : 0 ≤ e) (hn : 0 ≤ b) :
    b*e*y ≤ a*e*z := by
  have k := Rat.mul_nonneg hn (show 0 ≤ p*z-y by grind)
  have m := Rat.mul_nonneg hz (show 0 ≤ a-b*p by grind)
  have u := Rat.mul_nonneg he (show 0 ≤ a*z-b*y by grind)
  grind

theorem extra (paid base cost upper added b : Rat)
    (h : base + added - b*paid ≤ paid) (hc : paid + cost ≤ upper)
    (hk : 0 ≤ cost) (hb : 0 ≤ b) :
    base + cost + added - b*upper ≤ upper := by
  have v := Rat.mul_nonneg hb (show 0 ≤ upper-paid by grind)
  grind

-- The two local comparisons in the four-cell example.
def pos (x : Rat) := max 0 x

theorem common (c : Rat) (h : 1 ≤ c) :
    4 * (26/25 : Rat) ≤ 3 + 17*c/25 + pos (1-13*c/25) := by
  simp only [pos,Rat.max_def]
  split <;> grind

theorem lowCell (c : Rat) :
    (15/13 : Rat) ≤ 1 + 2*c/25 + pos (1-13*c/25) := by
  simp only [pos,Rat.max_def]
  split <;> grind

theorem separated :
    ((15/13 : Rat) + 8/5 + 1)/4 = 61/65 ∧
    (61/65 : Rat) < 1 ∧ 1 < (26/25 : Rat) := by grind

#print axioms plain
#print axioms weighted
#print axioms oneEdge
#print axioms extra
#print axioms common
#print axioms lowCell
#print axioms separated
end C90.Transport
