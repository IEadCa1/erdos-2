import Std
/-!
The concavity and positive-capacity lemmas used in LIMIT.md and PRODUCT.md.
The flow, intervals and assembly of the certificates are outside this file.
-/
namespace C90.Reciprocal

attribute [local simp] Rat.zero_add Rat.add_zero

theorem square (x : Rat) : 0 ≤ x*x := by
  by_cases h : x < 0
  · have h' : 0 ≤ -x := by grind
    have v := Rat.mul_nonneg h' h'
    grind
  · exact Rat.mul_nonneg (by grind) (by grind)

-- A supporting line for 1/x, avoiding division by r^2 in the proof.
theorem tangent (r y : Rat) (hy : 0 < y) : 2*r-y ≤ r*r*(1/y) := by
  have h := square (r-y)
  have c := Rat.div_mul_cancel (a:=1) (show y ≠ 0 by grind)
  apply Rat.le_of_mul_le_mul_right _ hy
  rw [Rat.mul_assoc, c]
  grind

def avg {α : Type} (xs : List α) (p f : α → Rat) :=
  (xs.map fun x => p x * f x).sum

theorem support {α : Type} (xs : List α) (p y : α → Rat) (r : Rat)
    (hp : ∀ i ∈ xs, 0 ≤ p i) (hy : ∀ i ∈ xs, 0 < y i) :
    2*r * (xs.map p).sum - avg xs p y ≤ r*r*avg xs p (fun i => 1/y i) := by
  induction xs with
  | nil => simp [avg] <;> grind
  | cons x xs ih =>
    have h := ih (fun i hi => hp i (by simp [hi])) (fun i hi => hy i (by simp [hi]))
    have a := Rat.mul_le_mul_of_nonneg_left (tangent r (y x) (hy x (by simp))) (hp x (by simp))
    simp only [avg,List.map_cons,List.sum_cons] at *
    grind

-- Jensen with a possibly larger incoming ratio r. It is enough to know
-- that the comparison edges carry at most the destination mass.
theorem incoming {α : Type} (xs : List α) (p y : α → Rat) (r : Rat)
    (hp : ∀ i ∈ xs, 0 ≤ p i) (hy : ∀ i ∈ xs, 0 < y i)
    (one : (xs.map p).sum = 1) (hr : 0 < r) (flow : avg xs p y ≤ r) :
    1/r ≤ avg xs p (fun i => 1/y i) := by
  have b := support xs p y r hp hy
  rw [one] at b
  have c := Rat.div_mul_cancel (a:=1) (show r ≠ 0 by grind)
  apply Rat.le_of_mul_le_mul_right _ hr
  rw [c]
  apply Rat.le_of_mul_le_mul_right _ hr
  grind

theorem tangentMin (y a z r : Rat) (h : 0 < r)
    (hz : z*z ≤ y*a) (hpos : 0 < y) :
    2*z ≤ y*r + a/r := by
  have c := Rat.div_mul_cancel (a:=a) (show r ≠ 0 by grind)
  have w := square (y*r-z)
  apply Rat.le_of_mul_le_mul_right _ h
  rw [Rat.add_mul, c]
  apply Rat.le_of_mul_le_mul_right _ hpos
  grind

-- U and X are the total allowed and assigned masses. F is the sum
-- of future costs. T and D are the proposed and actually lost charges.
theorem capacity (Q U X F V T D tail : Rat)
    (assign : X ≤ U) (pay : Q ≤ tail+X+V-D)
    (missing : T-D ≤ (U-X)*F)
    (covered : 0 ≤ tail) (nonneg : T ≤ V) (major : Q*F ≤ V)
    (budget : T ≤ U*F) :
    Q ≤ tail+U+V-T := by
  by_cases h : F ≤ 1
  · have p := Rat.mul_nonneg (show 0 ≤ U-X by grind) (show 0 ≤ 1-F by grind)
    grind
  · by_cases q : Q ≤ U
    · grind
    · have p := Rat.mul_nonneg (show 0 ≤ Q-U by grind) (show 0 ≤ F-1 by grind)
      grind

#print axioms tangent
#print axioms incoming
#print axioms tangentMin
#print axioms capacity
end C90.Reciprocal
