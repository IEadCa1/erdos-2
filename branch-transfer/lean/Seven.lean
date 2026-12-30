import Std

/-!
Scalar rearrangement estimates for SEVEN.md. The transposed support
operator, its positivity and the construction of the CRT couplings
are external to these local lemmas.
-/
namespace C90.Seven

theorem split (d w v y loss : Rat) :
    d*y-w*v=(d-loss-w)*v+d*(y-v)+loss*v := by grind

-- Pay part of a true increment with the support loss and keep its
-- difference from the fully ordered increment available.
theorem remaining (v y d t r s : Rat) :
    d*v+(r-s)*y = t*v+(r-s)*(y-v)+(d-t+r-s)*v := by grind

-- At 5 reserve the same amount from both rearrangements.
theorem reserve (y e d c a w h : Rat)
    (he : 0 ≤ e) (hle : e ≤ y) (hd : h ≤ d)
    (hb : h+2*a/3 ≤ c*(w-1/3)) :
    h*y ≤ d*y+(c*(w-1/3)-2*a/3-d)*e := by
  have u := Rat.mul_nonneg (show 0 ≤ d-h by grind) (show 0 ≤ y-e by grind)
  have v := Rat.mul_nonneg (show 0 ≤ c*(w-1/3)-2*a/3-h by grind) he
  grind

-- If the current conditional mass is below delta, only the previous
-- error can still be lost. The G part is paid by the matching lift.
theorem move (d D delta error prev G : Rat)
    (hd : d ≤ D) (hh : delta ≤ D)
    (he : 0 ≤ error) (hg : 0 ≤ G) (hb : error ≤ G+prev) :
    delta*error-max 0 (delta-d)*prev ≤ d*error+(D-d)*G := by
  by_cases h : d ≤ delta
  · have a := Rat.mul_nonneg (show 0 ≤ delta-d by grind) (show 0 ≤ G+prev-error by grind)
    have b := Rat.mul_nonneg (show 0 ≤ D-delta by grind) hg
    simp only [Rat.max_def]
    split <;> grind
  · have a := Rat.mul_nonneg (show 0 ≤ d-delta by grind) he
    have b := Rat.mul_nonneg (show 0 ≤ D-d by grind) hg
    simp only [Rat.max_def]
    split <;> grind

-- Cleared denominators in delta*(r/D-1/5) >= k*(r-B/5).
theorem comparison (r B D delta k : Rat)
    (h : D ≤ B) (hd : 0 ≤ D) (hr : B ≤ 5*r)
    (hk : 0 ≤ k) (ha : k*D ≤ delta) :
    k*D*(5*r-B) ≤ delta*(5*r-D) := by
  have a := Rat.mul_nonneg (show 0 ≤ delta-k*D by grind) (show 0 ≤ 5*r-D by grind)
  have b := Rat.mul_nonneg (Rat.mul_nonneg hk hd) (show 0 ≤ B-D by grind)
  grind

theorem ternary (b k H B r : Rat) (hk : 0 ≤ k)
    (hb : b=k*max 0 (H-B/5)) :
    k*(r-H/3-2*B/15) ≤ 2*b/3-k*(H-r) := by
  have a := Rat.mul_nonneg hk (show 0 ≤ max 0 (H-B/5) - (H-B/5) by
    simp only [Rat.max_def]
    split <;> grind)
  grind

theorem restore (k r R t : Rat) (hk : k ≤ 1) (hr : r ≤ R) :
    k*(R-t) ≤ k*(r-t)+(R-r) := by
  have a := Rat.mul_nonneg (show 0 ≤ 1-k by grind) (show 0 ≤ R-r by grind)
  grind

-- The line used to bound the quadratic clipping loss.
theorem tangent (u a v : Rat) :
    a*(2*u-a)-v*v ≤ 2*a*(u-v) := by
  have h : 0 ≤ (v-a)*(v-a) := by
    by_cases c : a ≤ v
    · exact Rat.mul_nonneg (by grind) (by grind)
    · have t := Rat.mul_nonneg (show 0 ≤ a-v by grind) (show 0 ≤ a-v by grind)
      grind
  grind

#print axioms split
#print axioms remaining
#print axioms reserve
#print axioms move
#print axioms comparison
#print axioms ternary
#print axioms restore
#print axioms tangent
end C90.Seven
