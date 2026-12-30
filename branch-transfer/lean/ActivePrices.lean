import Std

/-!
Local arithmetic in ACTIVE_PRICES.md. The geometric comparison and the
matrix hypotheses are separate from these statements.
-/

namespace C90.ActivePrices

theorem twoEnds (x y z : Rat) (x0 : 0 ≤ x) (y0 : 0 ≤ y) (z1 : z ≤ 1) :
    1-x-y ≤ (1-x)*(1-y) ∧ z-x ≤ (1-x)*z := by
  have a := Rat.mul_nonneg x0 y0
  have b := Rat.mul_nonneg x0 (show 0 ≤ 1-z by grind)
  grind

theorem box (a r d f p : Rat) (a0 : 0 ≤ a) (a1 : a ≤ 1)
    (d0 : 0 ≤ d) (f0 : 0 < f) (live : p = a*f) :
    f*(r*a-d*a*a) ≥ (r-d)*p := by
  rw [live]
  have := Rat.mul_nonneg (Rat.mul_nonneg (show 0 ≤ f by grind) d0)
    (Rat.mul_nonneg a0 (show 0 ≤ 1-a by grind))
  grind

theorem removeRank (G g P B e : Rat) (h : 0 ≤ G) (he : 0 ≤ e)
    (upper : G ≤ g+B) (test : 8*P ≤ 8*g+11*(G+e)*(G+e)) :
    8*P ≤ 8*g+11*(g+B+e)*(g+B+e) := by
  have := Rat.mul_nonneg (show 0 ≤ g+B-G by grind) (show 0 ≤ g+B+G+2*e by grind)
  grind

theorem barrier (g l P B e : Rat) (h : 0 ≤ g+B) (he : 0 ≤ e)
    (test : 8*P ≤ 8*g+11*(g+B+e)*(g+B+e))
    (probe : 8*l+11*(l+B+e)*(l+B+e) < 8*P) :
    l < g := by
  by_cases k : l < g
  · exact k
  · have := Rat.mul_nonneg (show 0 ≤ l-g by grind) (show 0 ≤ l+g+2*B+2*e by grind)
    grind

-- T is 32 times the average of levels e ≥ 4 with their geometric probabilities.
theorem histories (K H r s t u A B C D T : Rat) :
    32*(K-H)*A + 16*(K-r)*(B-A) + 8*(K-s)*(C-B)
      + 4*(K-t)*(D-C) + (K-u)*(T-2*D) =
    16*(K-2*H+r)*A + 8*(K-2*r+s)*B + 4*(K-2*s+t)*C
      + 2*(K-2*t+u)*D + (K-u)*T := by
  grind

theorem oneSided (a b full real paid : Rat) (order : 0 ≤ a) (le : a ≤ b)
    (pos : 0 ≤ paid) (credit : paid ≤ full-real) :
    b*real ≤ b*full-a*paid := by
  have := Rat.mul_nonneg order (show 0 ≤ full-real-paid by grind)
  have := Rat.mul_nonneg (show 0 ≤ b-a by grind) (show 0 ≤ full-real by grind)
  grind

#print axioms twoEnds
#print axioms box
#print axioms removeRank
#print axioms barrier
#print axioms histories
#print axioms oneSided

end C90.ActivePrices
