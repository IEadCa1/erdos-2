import Std

/-! Finite algebra for the two hidden-ideal comparisons.
    The reduction to submodular values on the trees, the cone
    enumeration and the real covering problem are separate. -/
namespace C90.LossGrid

-- The left and right inequalities are from one complete binary level.
theorem mixedFour (B C U V d e : Rat)
    (h : 0 ≤ d + 4*(C-B))
    (trit : d ≤ e)
    (sub : e ≤ 2*V-U) :
    4*(B-C) ≤ 2*V-U := by grind

-- The first five values are observed, the others are intermediate values at
-- one or two complete levels of the prefix tree.
theorem mixedThirtySix (l02 l11 l12 l20 l21 d1 d2 t1 t2 z : Rat)
    (l : 0 ≤ d1 + 4*(l21-l11))
    (r : d2 ≤ 2*l12-l02)
    (lt : 0 ≤ z + 9*(d2-d1))
    (rt : 0 ≤ z + 4*(t2-t1))
    (zh : z ≤ 2*t1)
    (th : t2 ≤ 3*l21-2*l20) :
    36*l11+9*l02+8*l20 ≤ 48*l21+18*l12 := by grind

-- A sharp obstruction to passing from the two-slice tests to the grid.
theorem exampleFails :
    48*(6:Rat)+18*12 < 36*12+9*8+8*9 := by grind

private theorem mulRight (a b x : Rat)
    (h : a ≤ b) (g : 0 ≤ x) : a*x ≤ b*x := by
  have := Rat.mul_nonneg (show 0 ≤ b-a by grind) g
  grind

-- Conditional data in one row of a depth-two grid.
theorem stepCost (D B C a k : Rat) (eq : 0 ≤ a + k*(C-B))
    (upper : a ≤ D) :
    k*(B-C) ≤ D := by grind

-- A signed upward move certifies an upper bound on the normalized cube.
theorem move (p q z u v : Rat) (hv : u ≤ v) (hz : 0 ≤ z) :
    p*u+q*v ≤ (p-z)*u+(q+z)*v := by
  have := mulRight u v z hv hz
  grind

-- For a thresholded sum on a subtree, the only nontrivial mixed
-- case has one ideal meeting the threshold and one missing it.
theorem threshold (a b c d : Rat) (low : 0 ≤ d) (dec : c ≤ a)
    (modular : a+b=c+d) :
    c ≤ a ∧ c ≤ a+b := by grind

#print axioms mixedFour
#print axioms mixedThirtySix
#print axioms exampleFails
#print axioms stepCost
#print axioms move
#print axioms threshold

end C90.LossGrid
