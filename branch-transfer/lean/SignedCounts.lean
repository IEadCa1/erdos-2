import Std

/-! Local facts used for signed counts and the two-parameter repair table.
The face-rank, enumeration and interpolation computations are separate. -/
namespace C90.SignedCounts

private theorem away (a b : Int) (h : a ≤ -b ∨ b ≤ a) (hb : 0 ≤ b) :
    b*b ≤ a*a := by
  have v : 0 ≤ (a-b)*(a+b) := by
    rcases h with hl|hr
    · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
    · exact Int.mul_nonneg (by omega) (by omega)
  grind

-- If two parent totals have sum 2 modulo 4 and agree with their
-- signed differences modulo 2, the two-level energy is at least 4.
theorem twoBits (p q x y a b k : Int)
    (hs : p + q = 4*k + 2)
    (hp : x = p + 2*a) (hq : y = q + 2*b) :
    4 ≤ (p-q)*(p-q) + 2*(x*x + y*y) := by
  have hx := away x 0 (by omega) (by omega)
  have hy := away y 0 (by omega) (by omega)
  by_cases h : p = q
  · have r : x ≠ 0 := by omega
    have s : y ≠ 0 := by omega
    have u := away x 1 (by omega) (by omega)
    have v := away y 1 (by omega) (by omega)
    have g := away (p-q) 0 (by omega) (by omega)
    omega
  · have z : p-q ≤ -2 ∨ 2 ≤ p-q := by omega
    have sq := away (p-q) 2 z (by omega)
    omega

-- Transport of an integral projected count one level to the right.
theorem adjacent (p k u v : Int) :
    p*(k-1)*u - p*k*v - (-p*u) = p*k*(u-v) := by grind

-- Per-pair bounds for an omitted signed coordinate.
theorem opposite (l r t delta : Rat)
    (h : t ≤ l-delta) (hh : 2*r ≤ 1+t) :
    delta ≤ 1+l-2*r := by grind

theorem same (l r t delta : Rat)
    (h : -2*r+delta ≤ 2*t) (hh : 2*t ≤ 1-l) :
    delta ≤ 1-l+2*r := by grind

-- A numerator sum smaller than the maximal 3*k forces n < 4*k.
theorem numerator (n k l q : Int) (hn : 0 < n)
    (h : l+2*q ≤ 3*k-1) (hx : (3*n-4)*k < n*(l+2*q)) :
    n < 4*k := by
  have step : 0 ≤ n*(3*k-1-(l+2*q)) := Int.mul_nonneg (by omega) (by omega)
  grind

#print axioms twoBits
#print axioms adjacent
#print axioms opposite
#print axioms same
#print axioms numerator
end C90.SignedCounts
