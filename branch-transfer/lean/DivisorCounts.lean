import Std

/-! Integral energy for any signed histogram, including the equality case.
    This file also records the last scalar step in a one-entry repair.
    The probabilities and the rank computation are checked separately. -/
namespace C90.DivisorCounts

def length : List Int → Int
  | [] => 0
  | _ :: xs => 1 + length xs

def total : List Int → Int
  | [] => 0
  | x :: xs => x + total xs

def energy : List Int → Int
  | [] => 0
  | x :: xs => x*x + energy xs

def error (h : Int) : List Int → Int
  | [] => 0
  | x :: xs => (x-h)*(x-h-1) + error h xs

theorem exactExpansion (xs : List Int) (h : Int) :
    energy xs = (2*h+1)*total xs - h*(h+1)*length xs + error h xs := by
  induction xs with
  | nil => simp [energy, total, length, error]
  | cons x xs ih =>
    simp only [energy, total, length, error]
    grind

private theorem term (x h : Int) : 0 ≤ (x-h)*(x-h-1) := by
  by_cases z : x ≤ h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
  · exact Int.mul_nonneg (by omega) (by omega)

theorem errorNonnegative (xs : List Int) (h : Int) : 0 ≤ error h xs := by
  induction xs with
  | nil => simp [error]
  | cons x xs ih =>
    exact Int.add_nonneg (term x h) ih

theorem zeroCriterion (xs : List Int) (h : Int) :
    error h xs = 0 ↔ ∀ x ∈ xs, x = h ∨ x = h+1 := by
  induction xs with
  | nil => simp [error]
  | cons x xs ih =>
    have r := term x h
    have t := errorNonnegative xs h
    simp only [error, List.forall_mem_cons]
    constructor
    · intro z
      have m : (x-h)*(x-h-1) = 0 := by omega
      have e := Int.mul_eq_zero.mp m
      exact ⟨by omega, ih.mp (by omega)⟩
    · rintro ⟨hz, hz'⟩
      have s := ih.mpr hz'
      rcases hz with hv|hv <;> rw [hv, s] <;> grind

theorem energyIdentity (xs : List Int) (Q B h r : Int)
    (hq : length xs = Q) (hb : total xs = B) (hr : B = Q*h+r) :
    Q*energy xs - B*B - r*(Q-r) = Q*error h xs := by
  rw [exactExpansion xs h, hq, hb, hr]
  grind

theorem signedCounts (xs : List Int) (Q B h r : Int) (pos : 0 < Q)
    (hq : length xs = Q) (hb : total xs = B) (hr : B = Q*h+r) :
    r*(Q-r) ≤ Q*energy xs - B*B ∧
    (Q*energy xs - B*B = r*(Q-r) ↔ ∀ x ∈ xs, x=h ∨ x=h+1) := by
  have id := energyIdentity xs Q B h r hq hb hr
  have nonneg := Int.mul_nonneg (Int.le_of_lt pos) (errorNonnegative xs h)
  constructor
  · omega
  · rw [← zeroCriterion xs h]
    constructor
    · intro z
      have e : Q*error h xs = 0 := by omega
      have t := Int.mul_eq_zero.mp e
      omega
    · intro z
      rw [z, Int.mul_zero] at id
      omega

theorem repairLimit (n original request correction : Rat)
    (h1 : n*(request-original) ≤ correction)
    (h2 : 0 ≤ 1-request-correction) :
    (1+n)*request ≤ 1+n*original := by grind

#print axioms exactExpansion
#print axioms errorNonnegative
#print axioms zeroCriterion
#print axioms energyIdentity
#print axioms signedCounts
#print axioms repairLimit
end C90.DivisorCounts
