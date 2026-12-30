import Std

/-!
Two local ingredients of TREE_DIGIT.md and TRIT_RATIO.md.
The tree can be unbalanced. The edge costs can have either sign.
The measure argument and the lifetime of the two sorting passes
are separate mathematical arguments in the notes.
-/
namespace C90.TreeDigit

inductive Tree where
  | leaf : Rat → Tree
  | join : Rat → Tree → Rat → Tree → Tree

def best : Tree → Rat
  | .leaf a => a
  | .join a l b r => min a (best l) + min b (best r)

def Boundary : Tree → Rat → Prop
  | .leaf a, p => p = a
  | .join a l b r, p => ∃ x y : Rat, p = x+y ∧
      (x = a ∨ Boundary l x) ∧ (y = b ∨ Boundary r y)

theorem attained (t : Tree) : Boundary t (best t) := by
  induction t with
  | leaf a => simp [best, Boundary]
  | join a l b r hl hr =>
    simp only [best, Boundary]
    refine ⟨min a (best l), min b (best r), rfl, ?_, ?_⟩
    · by_cases h : a ≤ best l
      · left; grind
      · right; rw [show min a (best l) = best l by grind]; exact hl
    · by_cases h : b ≤ best r
      · left; grind
      · right; rw [show min b (best r) = best r by grind]; exact hr

theorem least (t : Tree) : ∀ p : Rat, Boundary t p → best t ≤ p := by
  induction t with
  | leaf a =>
    intro p h
    simp only [Boundary] at h
    simp [best,h]
  | join a l b r hl hr =>
    intro p h
    simp only [Boundary] at h
    obtain ⟨x,y,hp,hx,hy⟩ := h
    have X : min a (best l) ≤ x := by
      cases hx with
      | inl e => grind
      | inr z => have := hl x z; grind
    have Y : min b (best r) ≤ y := by
      cases hy with
      | inl e => grind
      | inr z => have := hr y z; grind
    simp only [best]
    grind

theorem decides (t : Tree) :
    0 ≤ best t ↔ ∀ p, Boundary t p → 0 ≤ p := by
  constructor
  · intro h p g
    have := least t p g
    grind
  · intro h
    exact h _ (attained t)

theorem routing (u l r a b : Rat) (hu : 0 ≤ u) (hl : 0 ≤ l) (hr : 0 ≤ r)
    (ha : 0 ≤ a) (hb : 0 ≤ b) :
    u ≤ min (l+a) (r+b) ↔
    ∃ x y, 0 ≤ x ∧ x ≤ l ∧ 0 ≤ u-x ∧ u-x ≤ a ∧
           0 ≤ y ∧ y ≤ r ∧ 0 ≤ u-y ∧ u-y ≤ b := by
  constructor
  · intro h
    exact ⟨max 0 (u-a), max 0 (u-b), by grind⟩
  · rintro ⟨x,y,h⟩
    grind

-- The next identities are multiplied through by h+l.
theorem shares (h l : Rat) (hl : 0 ≤ l) (hh : l ≤ h) :
    0 ≤ l*l ∧ l*l ≤ l*(h+l) ∧ l*l+h*h ≤ h*(h+l) ∧
    h*h-l*l = (h-l)*(h+l) := by
  have := Rat.mul_nonneg hl hl
  have := Rat.mul_nonneg hl (show 0 ≤ h-l by grind)
  have := Rat.mul_nonneg hl (show 0 ≤ h by grind)
  grind

theorem gains (d h l : Rat) (hl : 0 ≤ l) (hh : l ≤ h) :
    min (d*(h+l)-l*l) ((d-h)*(h+l)+h*h) = d*(h+l)-h*l := by
  have := Rat.mul_nonneg hl (show 0 ≤ h-l by grind)
  rw [Rat.min_def]
  grind

theorem stability (d x h l : Rat) (_hx : 0 ≤ x)
    (hl : 0 ≤ l) (hh : l ≤ h) (hd : 2*x+h+l ≤ d) :
    3*d*(h+l) + 2*x*(h+l) + (h-l)*(h-l) ≤
       4*(d*(h+l)-h*l) := by
  have hn : 0 ≤ h+l := by grind
  have hm := Rat.mul_nonneg hn (show 0 ≤ d-2*x-h-l by grind)
  grind

theorem fraction (d h l : Rat) (hl : 0 ≤ l) (hh : l ≤ h) (hd : h+l ≤ d) :
    3*d*(h+l) ≤ 4*(d*(h+l)-h*l) := by
  have := stability d 0 h l (by decide) hl hh (by grind)
  have := Rat.mul_nonneg (show 0 ≤ h-l by grind) (show 0 ≤ h-l by grind)
  grind

#print axioms attained
#print axioms least
#print axioms decides
#print axioms routing
#print axioms shares
#print axioms gains
#print axioms stability
#print axioms fraction

end C90.TreeDigit
