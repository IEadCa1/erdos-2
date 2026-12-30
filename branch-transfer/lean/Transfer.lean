import Std

/-!
Core finite inequalities for mixed mod-four triangles and the counting argument.
These statements use no numerical output from the C++ programs.
-/
namespace C90.Transfer

-- 0..3 encode the residues, 4 is the null label.
abbrev Label := Fin 5

def agree (m : Nat) (x y : Label) : Nat :=
  if x.val < 4 ∧ y.val < 4 ∧ x.val % m = y.val % m then 1 else 0

def edges (m : Nat) (x y z : Label) :=
  agree m x y + agree m x z + agree m y z

-- Two old labels can be absent. A later one has a label; the inequality
-- remains true even when it too is absent.
theorem mixedTriangle : ∀ x y z : Label, edges 2 x y z ≤ 1 + 2 * edges 4 x y z := by
  decide

-- All three edge prices are debited before this implication is used.
theorem triangleWeight (w : Nat) (x y z : Label) :
    w * edges 2 x y z ≤ w + 2 * w * edges 4 x y z := by
  have h := Nat.mul_le_mul_left w (mixedTriangle x y z)
  rw [Nat.mul_add, Nat.mul_one, ← Nat.mul_assoc, Nat.mul_comm w 2] at h
  exact h

-- If the smaller law is preserved with probability r, its signed contrast
-- cannot jump arbitrarily. The two signs are checked separately.
theorem signedLink (e o e' o' r : Rat)
    (h0 : e + o = 1) (h1 : e' + o' = 1)
    (h2 : r*e ≤ e') (h3 : r*o ≤ o') :
    ((e'-o') - r*(e-o))^2 ≤ (1-r)^2 := by
  have he : 0 ≤ e'-r*e := by grind
  have ho : 0 ≤ o'-r*o := by grind
  have hp := Rat.mul_nonneg he ho
  have eq : (1-r)^2 - ((e'-o') - r*(e-o))^2 = 4*((e'-r*e)*(o'-r*o)) := by
    rw [show e' = 1 - o' by grind, show e = 1 - o by grind]
    grind
  grind

def cut (x : Rat) := max x 0

theorem cutMono (a b : Rat) (h : a ≤ b) : cut a ≤ cut b := by
  simp only [cut, Rat.max_def]
  split <;> split <;> grind

-- One hinge can pay all missing offers if they fit its slack.
theorem offers (old new credit : Rat)
    (h : credit ≤ cut old) (hd : credit ≤ old - new) :
    cut new + credit ≤ cut old := by
  unfold cut at *
  simp only [Rat.max_def] at *
  split <;> split <;> grind

-- A block of B selected columns receives exactly the increment left after
-- the first s columns. This is the numerator of the pricing fraction.
def block (s b x : Rat) := cut (s+b-x) - cut (s-x)

theorem blockBounds (s b x : Rat) (hb : 0 ≤ b) :
    0 ≤ block s b x ∧ block s b x ≤ b := by
  simp only [block, cut, Rat.max_def]
  split <;> split <;> grind

theorem addBlocks (s b d x : Rat) :
    block s b x + block (s+b) d x = block s (b+d) x := by
  unfold block
  rw [Rat.add_assoc s b d]
  grind

def fraction (before width threshold : Rat) :=
  max 0 (min 1 (1 - (threshold-before)/width))

theorem fractionMono (a b c d t u : Rat)
    (h1 : a ≤ b) (h2 : 0 < c) (h3 : c ≤ d) (h4 : u ≤ t) :
    fraction a c t ≤ fraction b d u := by
  have hd : 0 < d := by grind
  by_cases h : u ≤ b
  · have v : (u-b)/d ≤ 0 := by
      apply Rat.le_of_mul_le_mul_right _ hd
      rw [Rat.div_mul_cancel (show d ≠ 0 by grind)]
      grind
    simp only [fraction, Rat.max_def, Rat.min_def]
    grind
  · have v : (u-b)/d ≤ (t-a)/c := by
      apply Rat.le_of_mul_le_mul_right _ hd
      rw [Rat.div_mul_cancel (show d ≠ 0 by grind)]
      apply Rat.le_of_mul_le_mul_right _ h2
      rw [Rat.mul_assoc, Rat.mul_comm d c, ← Rat.mul_assoc, Rat.div_mul_cancel (show c ≠ 0 by grind)]
      have pos := Rat.mul_nonneg (show 0 ≤ u-b by grind) (show 0 ≤ d-c by grind)
      have pos' := Rat.mul_nonneg (show 0 ≤ (t-a)-(u-b) by grind) (show 0 ≤ d by grind)
      grind
    simp only [fraction, Rat.max_def, Rat.min_def]
    grind

-- Lower moment table for logarithm bins. A reciprocal upper bound on the
-- expected source share and a downward rounded size suffice to cap one row.
theorem sourceCharge (w scale fraction price : Rat)
    (hf : 0 ≤ fraction) (hw : w ≤ scale) (hp : scale * fraction ≤ price) :
    w * fraction ≤ price := by
  have h := Rat.mul_nonneg (show 0 ≤ scale-w by grind) hf
  grind

theorem countBarrier (Q J discount price n limit : Rat)
    (cover : Q + discount ≤ J + price * n) (hp : 0 ≤ price)
    (strict : J + price * limit < Q + discount) :
    limit < n := by
  apply Classical.byContradiction
  intro h
  have v := Rat.mul_nonneg hp (show 0 ≤ limit - n by grind)
  grind

#print axioms mixedTriangle
#print axioms triangleWeight
#print axioms signedLink
#print axioms offers
#print axioms blockBounds
#print axioms addBlocks
#print axioms fractionMono
#print axioms sourceCharge
#print axioms countBarrier
end C90.Transfer
