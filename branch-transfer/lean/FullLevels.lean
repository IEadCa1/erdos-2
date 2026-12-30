import Std

/-!
Integer cut comparison for FULL_LEVELS.md. Clear the common denominator.
A state records counts on the two sides of a cut, the cost of edges
strictly inside the node, and the exterior weight per leaf. At a split
each cross edge has weight q. Sizes of the two child nodes coincide.
The hypothesis T ≤ (p+q*m)*m tests only the two whole child subtrees.
-/
namespace C90.FullLevels

inductive Cut (T : Nat) : Nat → Nat → Nat → Nat → Prop where
  | leaf (x u p : Nat) (h : x+u=1) : Cut T x u 0 p
  | node (x u y v a b p q m : Nat)
    (h : x+u=m) (j : y+v=m) (cap : T ≤ (p+q*m)*m)
    (left : Cut T x u a (p+q*m))
    (right : Cut T y v b (p+q*m)) :
    Cut T (x+y) (u+v) (a+b+q*(x*v+y*u)) p

-- If the selected side is smaller in total, use one nonempty child
-- with at most half of its leaves selected, or the only nonempty one.
theorem small (T x u y v a b p q m : Nat)
    (h : x+u=m) (j : y+v=m)
    (ha : 0 < x → T ≤ a+(p+q*m)*x)
    (hb : 0 < y → T ≤ b+(p+q*m)*y)
    (pos : 0<x+y) (hle : x+y ≤ u+v) :
    T ≤ a+b+q*(x*v+y*u)+p*(x+y) := by
  by_cases first : 0<x ∧ (x≤u ∨ y=0)
  · have q1 := ha first.1
    have q2 : y*x ≤ y*u := by
      rcases first.2 with r | r
      · exact Nat.mul_le_mul_left _ r
      · simp [r]
    have q3 := Nat.mul_le_mul_left q q2
    rw [← j] at q1
    grind
  · have q1 := hb (by omega)
    have q2 : x*y ≤ x*v := by
      by_cases hh : x=0
      · simp [hh]
      · exact Nat.mul_le_mul_left _ (by omega)
    have q3 := Nat.mul_le_mul_left q q2
    rw [← h] at q1
    grind

-- No bound on the two orientations is needed when a node has no
-- internal cut. At its parent the exterior bound pays for a whole node.
theorem below {T x u a p : Nat} (tree : Cut T x u a p) :
    0<x → 0<u → (T ≤ a+p*x ∧ T ≤ a+p*u) := by
  induction tree with
  | leaf x u p h => omega
  | node x u y v a b p q m h j cap _ _ l r =>
    intro hx hu
    have px : 0<x → T ≤ a+(p+q*m)*x := by
      intro t
      by_cases s : u=0
      · have : x=m := by omega
        rw [this]
        omega
      · exact (l t (by omega)).1
    have pu : 0<u → T ≤ a+(p+q*m)*u := by
      intro t
      by_cases s : x=0
      · have : u=m := by omega
        rw [this]
        omega
      · exact (l (by omega) t).2
    have py : 0<y → T ≤ b+(p+q*m)*y := by
      intro t
      by_cases s : v=0
      · have : y=m := by omega
        rw [this]
        omega
      · exact (r t (by omega)).1
    have pv : 0<v → T ≤ b+(p+q*m)*v := by
      intro t
      by_cases s : y=0
      · have : v=m := by omega
        rw [this]
        omega
      · exact (r (by omega) t).2
    by_cases le : x+y ≤ u+v
    · have t := small _ _ _ _ _ _ _ _ _ _ h j px py hx le
      have s := Nat.mul_le_mul_left p le
      omega
    · have t := small T u x v y a b p q m (by omega) (by omega) pu pv hu (by omega)
      have s := Nat.mul_le_mul_left p (show u+v ≤ x+y by omega)
      have eq : u*y+v*x=x*v+y*u := by grind
      rw [eq] at t
      omega

theorem minimum_cut {T x u a : Nat} (tree : Cut T x u a 0)
    (hx : 0 < x) (hu : 0 < u) : T ≤ a := by
  simpa using (below tree hx hu).1

-- The last pointwise energy comparison in the case with no odd leaves.
theorem even_only (h e energy w : Int)
    (hh : 1 ≤ h) (he : e ≤ energy) (hw : 0 ≤ w) :
    h+e-2 ≤ h*(h-2)+energy+2*(h-1)*w := by
  have q := Int.mul_nonneg (show 0 ≤ h-1 by omega) hw
  by_cases s : h=1
  · grind
  · have t := Int.mul_nonneg (show 0 ≤ h-1 by omega) (show 0 ≤ h-2 by omega)
    grind

#print axioms small
#print axioms below
#print axioms minimum_cut
#print axioms even_only
end C90.FullLevels
