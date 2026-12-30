import Std

/-! Algebra of recycling only the unclaimed coefficient of a fixed edge.
All fees, bounds on conditional means and prices are checked separately. -/
namespace C90.Allocation

-- The second case is the ordinary price alone paying the request.
theorem sufficient (r c z w h : Rat)
    (hr : 0 ≤ r) (hw : 0 ≤ w) (hz : z = c ∨ h ≤ r*z) :
    min h (r*(c+w)) ≤ r*(z+w) := by
  have p := Rat.mul_nonneg hr hw
  simp only [Rat.min_def]
  rcases hz with e|e <;> split <;> grind

-- The decrease on the left of the sign test can cover the increase
-- of the scalar deduction on the right, on the same upper allowance.
theorem capacity (k v loss c g h : Rat) (ha : v ≤ k-c*g)
    (hb : c*(h-g) ≤ loss) : v-loss ≤ k-c*h := by grind

-- A retained positive overlay w may still be spent in full. The
-- new scalar profile can gain at most (b-z) times the incidence.
theorem payment (w b z u v x y : Rat)
    (hz : z ≤ b) (hy : y ≤ x) (hu : v ≤ u+b-z) (h0 : 0 ≤ y) :
    (z+w)*x+v*y ≤ (b+w)*x+u*y := by
  have a := Rat.mul_nonneg (show 0 ≤ b-z by grind) (show 0 ≤ x-y by grind)
  have t := Rat.mul_nonneg (show 0 ≤ u+b-z-v by grind) h0
  grind

#print axioms sufficient
#print axioms capacity
#print axioms payment
end C90.Allocation
