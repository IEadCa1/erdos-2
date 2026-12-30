import Std

/-! Local CRT facts for PROJECTION.md. The probabilistic use of the map
and the flow algorithm are separate from these elementary statements. -/
namespace C90.Overwrite

def low (x r m : Nat) : Nat := r % m + m * (x / m)

theorem target (x r m : Nat) : low x r m % m = r % m := by
  unfold low
  rw [Nat.add_mul_mod_self_left, Nat.mod_mod]

theorem fixed (x r m : Nat) (h : x % m = r % m) : low x r m = x := by
  unfold low
  rw [← h, Nat.mod_add_div]

-- On one prime coordinate the two moduli are comparable by divisibility.
theorem shallow (x a r n m : Nat) (hd : n ∣ m)
    (ha : a % n = r % n) : low x r m % n = a % n := by
  calc
    low x r m % n = low x r m % m % n := (Nat.mod_mod_of_dvd _ hd).symm
    _ = r % n := by rw [target, Nat.mod_mod_of_dvd _ hd]
    _ = a % n := ha.symm

theorem deep (x a r n m : Nat) (hd : m ∣ n)
    (hx : x % n = a % n) (ha : a % m = r % m) :
    low x r m % n = a % n := by
  have h : x % m = r % m := by
    calc
      x % m = x % n % m := (Nat.mod_mod_of_dvd _ hd).symm
      _ = a % m := by rw [hx, Nat.mod_mod_of_dvd _ hd]
      _ = r % m := ha
  rw [fixed x r m h,hx]

-- Cleared denominators of the upper set inequality.
theorem charge (m deficit allowance survival assigned mass p : Rat)
    (hs : m*deficit=allowance-m*assigned)
    (h : mass ≤ (survival-m*assigned)*p) :
    (allowance-survival)*p+mass ≤ m*deficit*p := by
  rw [hs]
  grind

theorem two (q x y b : Rat) (hx : x ≤ q) (hb : b ≤ 1)
    (hy : b*x ≤ y) : b*q ≤ q-x+y := by
  have h := Rat.mul_nonneg (show 0 ≤ 1-b by grind) (show 0 ≤ q-x by grind)
  grind

#print axioms target
#print axioms fixed
#print axioms shallow
#print axioms deep
#print axioms charge
#print axioms two
end C90.Overwrite
