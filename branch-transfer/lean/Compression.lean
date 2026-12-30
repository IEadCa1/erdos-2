import Std

/-! Arithmetic for the alphabet restriction and the optional two-axis encoding.
The input N is the greatest excluded modulus, so the minimum is N+1.
No assertions about the existence of a covering are assumed here. -/

namespace C90.Compression

theorem floorDrop {N p q : Nat} (hp : 0 < p) (hpq : p ≤ q)
    (threshold : N ≤ p*q) : N/p - N/q ≤ q-p := by
  have hq : 0 < q := by omega
  have base := Nat.div_mul_le_self N p
  have h := Nat.div_le_of_le_mul threshold
  have h₁ : (N/p)*(q-p) ≤ q*(q-p) := Nat.mul_le_mul_right (q-p) h
  have h₂ : (N/p)*q = (N/p)*p + (N/p)*(q-p) := by
    rw [← Nat.left_distrib, Nat.add_sub_of_le hpq]
  have h₃ : (N/p-(q-p))*q ≤ N := by
    rw [Nat.sub_mul, Nat.mul_comm (q-p) q]
    omega
  have h₄ := (Nat.le_div_iff_mul_le hq).mpr h₃
  omega

theorem remaining {N p q bad : Nat} (hp : 0 < p) (hpq : p ≤ q)
    (threshold : N ≤ p*q) (hbad : bad ≤ N/p - N/q) :
    p ≤ q-bad := by
  have := floorDrop hp hpq threshold
  omega

-- A cell removed at exponent one must have its cofactor in this interval.
theorem badRange {N p q d : Nat} (hp : 0 < p) (hq : 0 < q)
    (small : d*p ≤ N) (large : N < d*q) :
    N/q < d ∧ d ≤ N/p :=
  ⟨(Nat.div_lt_iff_lt_mul hq).mpr large, (Nat.le_div_iff_mul_le hp).mpr small⟩

-- If the q exponent is e+1 and f is the p exponent, the new length is
-- u+(a+1)e+f. The first u levels keep all unaffected rows separate.
def length (a u e f : Nat) := u+(a+1)*e+f

theorem strictLength {a u e f k g : Nat} (he : e < k) (hf : f ≤ a) :
    length a u e f < length a u k g := by
  have h := Nat.mul_le_mul_left (a+1) (show e+1 ≤ k by omega)
  rw [Nat.mul_succ] at h
  unfold length
  omega

theorem uniqueLength {a u e f k g : Nat} (hf : f ≤ a) (hg : g ≤ a)
    (eq : length a u e f = length a u k g) : e = k ∧ f = g := by
  by_cases he : e < k
  · have := strictLength (u:=u) (g:=g) he hf
    omega
  by_cases hk : k < e
  · have := strictLength (u:=u) (g:=f) hk hg
    omega
  have ee : e=k := by omega
  subst k
  unfold length at eq
  omega

theorem lengthBounds {a u e f L : Nat} (hf : f ≤ a) (hu : a < u)
    (hL : u+a ≤ L) :
    a < length a u e f ∧ u ≤ length a u e f ∧ length a u e f ≤ L*(e+1) := by
  have h := Nat.mul_le_mul_right e (show a+1 ≤ L by omega)
  unfold length
  rw [Nat.mul_succ]
  omega

#print axioms floorDrop
#print axioms remaining
#print axioms badRange
#print axioms uniqueLength
#print axioms lengthBounds
end C90.Compression
