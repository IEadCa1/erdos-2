import Std

/-! Local identities for measuring what a deleted divisibility family
must cover. The history law and the numerical upper tables are external. -/
namespace C90.Spread

-- Both arguments increase on additional powers, with the smaller
-- of the two growth rates supplied by the deleted divisors.
theorem increment (x y a d e : Rat) (hy : 0 ≤ y) (hd : 0 ≤ d) (he : d ≤ e) :
    max 0 (x-a) - max 0 (x-y-a) + (if a < x then d else 0) ≤
    min (max 0 (x+e-a)) (y+d) := by
  simp only [Rat.max_def, Rat.min_def]
  split <;> split <;> split <;> split <;> grind

-- Increase in a local hinge in units of the terminal reciprocal.
theorem extra (x y u v : Rat) (h : x ≤ y) (hi : u ≤ y-x) (hv : v ≤ y) :
    max 0 (min u v) ≤ max 0 y-max 0 x := by
  simp only [Rat.max_def, Rat.min_def]
  split <;> split <;> split <;> grind

theorem moment (m b z : Rat) :
    (2+z)*m-2*b = (2+z)*(m-b)+b*z := by grind

-- h bounds the scaled mass of the holes. c is the mass removed
-- with the first parents. p is the number of children per parent.
theorem parents (h c m p x t : Rat)
    (hp : 0 ≤ p) (ha : h ≤ c + p*m) (hm : m ≤ x+t) :
    h-c-p*t ≤ p*x := by
  have k := Rat.mul_nonneg hp (show 0 ≤ x+t-m by grind)
  grind

-- A list of positive factors starting at one can be embedded into
-- the powers of two when the quotient between neighbors is at most two.
theorem embed (f : Nat → Nat) (start : f 0 = 1)
    (step : ∀ j, f (j+1) ≤ 2 * f j) (n : Nat) : f n ≤ 2^n := by
  induction n with
  | zero => simp [start]
  | succ k ih =>
    rw [Nat.pow_succ, Nat.mul_comm]
    exact Nat.le_trans (step k) (Nat.mul_le_mul_left 2 ih)

#print axioms increment
#print axioms extra
#print axioms moment
#print axioms parents
#print axioms embed
end C90.Spread
