import Std

/-!
Local inequalities for the uniform reserve, the normalized pair
of loads and the trit increment on the seven-hit. See SIXTEEN.md.
All hypotheses about supports, cells and ordering remain external.
-/
namespace C90.Variable

theorem room (W X z total Z m eta g : Rat)
    (disjoint : X+z ≤ total) (spare : g ≤ W-total-Z-eta-m) :
    Z+eta+m+z+g ≤ W-X := by grind

theorem fifthReserve (B C r Z l m g u v z eta : Rat)
    (hit : Z+eta+m+g+z ≤ B) (miss : r ≤ C) (h : l = m+g)
    (hu : u ≤ eta) (hv : v ≤ z) (hz : 0 ≤ Z) (he : 0 ≤ eta) (hp : 0 ≤ z) :
    let w := min (C-r) (B-Z-eta-m-z-g)
    0 ≤ w ∧ w+l ≤ B ∧ w+l+u+v ≤ B-Z ∧ w+r ≤ C := by
  simp only [Rat.min_def]
  split <;> grind

-- Inverse intercepts A,B and a rate t on an incoming source.
theorem normalized (A B t : Rat) (hA : 0 ≤ A) (ht : 0 ≤ t) (u : t ≤ 1) :
    max A (t*B) ≤ A+t*max 0 (B-A) := by
  have h := Rat.mul_nonneg hA (show 0 ≤ 1-t by grind)
  have f := Rat.mul_nonneg ht (show 0 ≤ max 0 (B-A)-(B-A) by grind)
  have g := Rat.mul_nonneg ht (show 0 ≤ max 0 (B-A) by grind)
  grind

theorem surplus (p d f : Rat) (hp : 0 ≤ p) (hd : 0 ≤ d) (hf : 0 ≤ f) :
    let l := min f (3*max 0 (p-d)/2)
    0 ≤ l ∧ l ≤ f ∧ 2*l ≤ 3*p ∧ min d p + 2*l/3 ≤ p := by
  simp only [Rat.min_def,Rat.max_def]
  grind

theorem squared (x t : Rat) (ht : t ≤ 1) :
    max 0 (t-x)*max 0 (t-x) ≤
      max 0 (max 0 (1-x)*max 0 (1-x) - (1-t)*(1-t)) := by
  by_cases hx : t ≤ x
  · have e : max 0 (t-x) = 0 := by grind
    rw [e]; grind
  · have p := Rat.mul_nonneg (show 0 ≤ 1-t by grind) (show 0 ≤ t-x by grind)
    have e : max 0 (t-x) = t-x := by grind
    have a : max 0 (1-x) = 1-x := by grind
    rw [e,a]; grind

theorem absence (t v x q : Rat) (price : t ≤ v) (occ : x ≤ q) :
    t*q-v*(q-x) ≤ t*x := by
  have := Rat.mul_nonneg (show 0 ≤ v-t by grind) (show 0 ≤ q-x by grind)
  grind

#print axioms room
#print axioms fifthReserve
#print axioms normalized
#print axioms surplus
#print axioms squared
#print axioms absence
end C90.Variable
