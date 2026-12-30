import Std

/-!
The mod-12 obstruction in TRIPLES.md, Section 8. The pointwise inequality
uses four unrestricted integers. Taking any probability average yields
the corresponding inequality on agreement probabilities.
-/

namespace C90.Lattice

def same (m a b : Int) : Prop := a % m = b % m

instance (m a b : Int) : Decidable (same m a b) := by
  unfold same
  infer_instance

def mark (m a b : Int) : Int := if same m a b then 1 else 0

theorem parent (a b c d : Int)
    (h1 : same 2 a b) (h2 : same 2 c d) (h3 : same 2 a c)
    (h4 : ¬same 4 a c) (h5 : ¬same 4 a d) (h6 : ¬same 4 b c) :
    same 4 a b ∧ same 4 c d := by
  unfold same at *
  omega

theorem pigeon (a b c d : Int) :
    same 3 a b ∨ same 3 a c ∨ same 3 a d ∨
    same 3 b c ∨ same 3 b d ∨ same 3 c d := by
  unfold same
  omega

theorem together (a b : Int) (h : same 4 a b) (u : same 3 a b) :
    same 12 a b := by
  unfold same at *
  omega

theorem bounds (m a b : Int) : 0 ≤ mark m a b ∧ mark m a b ≤ 1 := by
  unfold mark
  split <;> omega

theorem one (m a b : Int) : mark m a b = 1 ↔ same m a b := by
  unfold mark
  split <;> grind

theorem cycle (a b c d : Int) :
    mark 2 a c ≤
      (1-mark 2 a b)+(1-mark 2 c d)+
      mark 4 a c + mark 4 a d + mark 4 b c +
      mark 3 a c + mark 3 a d + mark 3 b c + mark 3 b d +
      mark 12 a b + mark 12 c d := by
  have h := parent a b c d
  have k := pigeon a b c d
  have l := together a b
  have m := together c d
  have j1 := bounds 2 a c
  have j2 := bounds 2 a b
  have j3 := bounds 2 c d
  have j4 := bounds 4 a c
  have j5 := bounds 4 a d
  have j6 := bounds 4 b c
  have j7 := bounds 3 a c
  have j8 := bounds 3 a d
  have j9 := bounds 3 b c
  have j10 := bounds 3 b d
  have j11 := bounds 12 a b
  have j12 := bounds 12 c d
  simp only [← one] at h k l m
  by_cases z : mark 2 a c = 1 ∧ mark 2 a b = 1 ∧ mark 2 c d = 1 ∧
    mark 4 a c ≠ 1 ∧ mark 4 a d ≠ 1 ∧ mark 4 b c ≠ 1 ∧
    mark 3 a c ≠ 1 ∧ mark 3 a d ≠ 1 ∧ mark 3 b c ≠ 1 ∧ mark 3 b d ≠ 1 ∧
    mark 12 a b ≠ 1 ∧ mark 12 c d ≠ 1
  · grind
  · omega

-- The indicated table would require 3/4 <= 1/2.
theorem gap : (2 - 1 - 1 - 3/4 + 1/2 : Rat) = -1/4 := by grind

#print axioms parent
#print axioms pigeon
#print axioms together
#print axioms cycle
#print axioms gap
end C90.Lattice
