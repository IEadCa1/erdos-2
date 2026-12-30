import Std

/-! Delayed marks and the two affine endpoint tests for the net load. -/
namespace C90.Reveal

theorem delayed (a b c d t : Rat) (ht : 0 ≤ t) (hu : t ≤ 1) :
    max (t*a+(1-t)*c) (t*b+(1-t)*d) ≤ t*max a b+(1-t)*max c d := by
  have h0 := Rat.mul_nonneg ht (show 0 ≤ max a b-a by simp only [Rat.max_def]; split <;> grind)
  have h1 := Rat.mul_nonneg ht (show 0 ≤ max a b-b by simp only [Rat.max_def]; split <;> grind)
  have h2 := Rat.mul_nonneg (show 0 ≤ 1-t by grind) (show 0 ≤ max c d-c by simp only [Rat.max_def]; split <;> grind)
  have h3 := Rat.mul_nonneg (show 0 ≤ 1-t by grind) (show 0 ≤ max c d-d by simp only [Rat.max_def]; split <;> grind)
  rw [Rat.max_def]
  split <;> grind

theorem affine (a b x l r : Rat) (hl : l ≤ x) (hr : x ≤ r) :
    min (a+l*b) (a+r*b) ≤ a+x*b := by
  by_cases h : 0 ≤ b
  · have := Rat.mul_nonneg (show 0 ≤ x-l by grind) h
    simp only [Rat.min_def]
    split <;> grind
  · have := Rat.mul_nonneg (show 0 ≤ r-x by grind) (show 0 ≤ -b by grind)
    simp only [Rat.min_def]
    split <;> grind

theorem difference (v w d l h : Rat) (hl : l ≤ v) (hh : w ≤ h) (hv : w ≤ v) :
    max 0 (l-max h d) ≤ max 0 (v-d)-max 0 (w-d) := by
  simp only [Rat.max_def]
  split <;> split <;> split <;> split <;> grind

#print axioms delayed
#print axioms affine
#print axioms difference
end C90.Reveal
