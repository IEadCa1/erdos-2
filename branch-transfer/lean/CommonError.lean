import Std

/-!
The scalar inequalities for a signed measure on the binary tree.
The hypotheses include a bound for the variation on each parity class.
The identification of the measures in the covering problem is on paper.
-/

namespace C90.CommonError

private theorem sq (x : Rat) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact Rat.mul_nonneg h h
  · have := Rat.mul_nonneg (show 0 ≤ -x by grind) (show 0 ≤ -x by grind)
    grind

def total : List Rat → Rat
  | [] => 0
  | a :: l => a + total l

def energy : List Rat → Rat
  | [] => 0
  | a :: l => a*a + energy l

theorem energy_le (z : List Rat) (hp : ∀ x ∈ z, 0 ≤ x) :
    0 ≤ total z ∧ energy z ≤ total z * total z := by
  induction z with
  | nil => simp [total, energy]
  | cons a l ih =>
    simp only [List.forall_mem_cons] at hp
    have h := ih hp.2
    have x := Rat.mul_nonneg hp.1 h.1
    simp only [total, energy]
    grind

theorem parity (P Q u v n m R T b : Rat)
    (hp : 0 ≤ P) (hq : 0 ≤ Q) (hn : 0 ≤ n) (hm : 0 ≤ m)
    (pos : u = P-2*n) (neg : v = Q-2*m)
    (variation : P+Q ≤ R) (budget : n+m ≤ T)
    (raw1 : u-v ≤ b) (raw2 : v-u ≤ b) :
    2 * (P*P + Q*Q) ≤ R*R + (b+2*T)*(b+2*T) := by
  have a := Rat.mul_nonneg (show 0 ≤ R-P-Q by grind) (show 0 ≤ R+P+Q by grind)
  have c := Rat.mul_nonneg (show 0 ≤ b+2*T-P+Q by grind)
    (show 0 ≤ b+2*T+P-Q by grind)
  grind

theorem threeRanks (E₂ E₃ R T b : Rat)
    (two : 2*E₂ ≤ R*R+(b+2*T)*(b+2*T))
    (three : 2*E₃ ≤ R*R+(b+2*T)*(b+2*T)) :
    E₂/4 + E₃/8 ≤ 3*R*R/16+3*T*T+b*b/4 := by
  have := sq (b-6*T)
  grind

theorem pay (x y z b B f g : Rat)
    (first : -B ≤ z) (second : z ≤ B) (test : b*b/4 ≤ x+z*z+f)
    (later : y ≤ g+b*b/4) :
    y-x ≤ g+f+B*B := by
  have := Rat.mul_nonneg (show 0 ≤ B-z by grind) (show 0 ≤ B+z by grind)
  grind

-- Positive corner 1/16384 with off-diagonal contraction b/256.
theorem rawCorner (x b : Rat) :
    x*x/16384+2*x*b/256=(x+64*b)*(x+64*b)/16384-b*b/4 := by
  grind

#print axioms energy_le
#print axioms parity
#print axioms threeRanks
#print axioms pay
#print axioms rawCorner
end C90.CommonError
