import Std

/-!
Local identities for ANCHOR.md and the lower example in SAMPLES.md.
No enumeration of rational polytopes is assumed in this file.
-/
namespace C90.Anchor

-- Sizes of the two kinds of odd residue and the exceptional even one.
theorem total (a b h : Int) :
    a*(a-b+2*h)+b*(b-a+2*h)+h*(2*(a+b)+4*(h-1)) =
    (a-b)^2 + 4*h*(a+b+h-1) := by grind

-- A single changed vote cannot reverse a strictly positive majority.
theorem single (d q : Int) (hq : -1 ≤ q) (hr : q ≤ 1) :
    0 ≤ d*(d+q) := by
  by_cases h : d = 0
  · simp [h]
  by_cases t : 0 < d
  · exact Int.mul_nonneg (by omega) (by omega)
  have h₁ : 0 ≤ (-d)*(-(d+q)) := Int.mul_nonneg (by omega) (by omega)
  grind

-- The loss on the opposite side of a parity split.
theorem width (k b t r : Rat) (hb : 0 ≤ b)
    (h : k*(k-b) ≤ 2*b*t) (hl : 0 ≤ r) :
    k*(k-1) ≤ (b-1)*k + 2*b*(t+r) := by
  have u := Rat.mul_nonneg hb hl
  grind

-- The value of the signed pair coefficient.
theorem rewrite_pair (s t u v r q R : Rat) :
    2*(v-(u+s+t-1)/2)-R+2*(s-r+t-q)
    =1+(2*v-u)-(2*r-s)-(2*q-t)-R := by grind

-- The four-point relation propagates around the indicated 5-cycle.
theorem oddCycle (a b c d e : Rat) (hab : a+b=0) (hbc : b+c=0)
    (hcd : c+d=0) (hde : d+e=0) (hea : e+a=0) :
    a=0 ∧ b=0 ∧ c=0 ∧ d=0 ∧ e=0 := by grind

-- The three parity objects have four possible partitions.  The split
-- of the isolated-1 cases has to be equal on its two sides.
theorem twelve (s a b c d x y common : Nat)
    (hn : a+b+c+d=3*s)
    (h1 : a+b=2*s) (h2 : a+c=2*s) (h3 : a+d=2*s)
    (hc : x+y=c) (hx : common+x=s) (hy : common+y=s) :
    12 ∣ 3*s := by omega

#print axioms total
#print axioms single
#print axioms width
#print axioms rewrite_pair
#print axioms oddCycle
#print axioms twelve
end C90.Anchor
