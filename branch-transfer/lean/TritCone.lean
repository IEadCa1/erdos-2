import Std

/-!
A formal check of the 15/11 inequality on an arbitrary additive domain.
The chain-integral representation and its application to ideals are
proved separately in TRIT_CONE.md.
-/

namespace C90.TritCone

abbrev J := Fin 3

structure Prices (α : Type) [Add α] where
  F : J → α → Rat
  G : J → α → Rat
  H : α → Rat
  fpos : ∀ i x, 0 ≤ F i x
  fs : ∀ i x y, F i x + F i y ≤ F i (x+y)
  gs : ∀ i x y, G i x + G i y ≤ G i (x+y)
  lin : ∀ x y, H (x+y) = H x + H y
  top : ∀ i x, F i x + G i x ≤ H x
  singles : ∀ i j k : J, i ≠ j → i ≠ k → j ≠ k →
      ∀ x, F j x + F k x ≤ G i x
  pairs : ∀ i j k : J, i ≠ j → i ≠ k → j ≠ k →
      ∀ x, G j x + G k x ≤ H x + F i x

variable {α : Type} [Add α] (p : Prices α)
variable (A B S : J → α) (D V : α)

theorem rotate (i j k : J) (hij : i ≠ j) (hik : i ≠ k) (hjk : j ≠ k)
    (d : D = A i + S i) (t : S i = A j + B k) (u : S i = A k + B j)
    (v : V = B i + S i) (w : D + B i = V + A i) :
    p.G i (A i) ≤ p.H (A i) ∧
    p.G j (A j) + p.F k (B k) + p.G k (A k) + p.F j (B j)
        ≤ p.H D - p.H (A i) + p.F i (S i) ∧
    p.G i (A i) + p.F j (B j) + p.F k (B k) ≤ p.G i D ∧
    p.F i (B i) + p.F i (S i) ≤ p.F i V ∧
    p.F i D + p.F i (B i) + p.G i (A i) + p.F j V + p.F k V
        ≤ p.H D + p.H (B i) ∧
    p.G j D + p.G k D ≤ p.H D + p.F i D ∧
    p.H D = p.H (A i) + p.H (A j) + p.H (B k) := by
  have a := p.lin (A i) (S i)
  have b := p.lin (A j) (B k)
  have c := p.lin D (B i)
  have r1 := p.top i (A i)
  have r2 := p.fpos i (A i)
  have r3 := p.pairs i j k hij hik hjk (S i)
  have r4 := p.gs j (A j) (B k)
  have r5 := p.gs k (A k) (B j)
  have r6 := p.singles j i k hij.symm hjk hik (B k)
  have r7 := p.singles k i j hik.symm hjk.symm hij (B j)
  have r8 := p.fpos i (B k)
  have r9 := p.fpos i (B j)
  have r10 := p.gs i (A i) (S i)
  have r11 := p.singles i j k hij hik hjk (S i)
  have r12 := p.fs j (A k) (B j)
  have r13 := p.fpos j (A k)
  have r14 := p.fs k (A j) (B k)
  have r15 := p.fpos k (A j)
  have r16 := p.fs i (B i) (S i)
  have r17 := p.top i (D + B i)
  have r18 := p.fs i D (B i)
  have r19 := p.gs i V (A i)
  have r20 := p.singles i j k hij hik hjk V
  have r21 := p.pairs i j k hij hik hjk D
  grind

def total (f : J → Rat) : Rat := f 0 + f 1 + f 2

set_option maxHeartbeats 2000000 in
theorem three (d : ∀ i, D = A i + S i)
    (s : ∀ i j k : J, i ≠ j → i ≠ k → j ≠ k → S i = A j + B k)
    (v : ∀ i, V = B i + S i) (w : ∀ i, D + B i = V + A i) :
    11 * (total (fun i => p.F i (B i)) + total (fun i => p.G i (A i))) ≤ 15 * p.H D := by
  have step (i j k : J) (u : i ≠ j) (t : i ≠ k) (z : j ≠ k) :=
    rotate p A B S D V i j k u t z (d i) (s i j k u t z)
      (s i k j t u z.symm) (v i) (w i)
  have a := step 0 1 2 (by decide) (by decide) (by decide)
  have b := step 1 2 0 (by decide) (by decide) (by decide)
  have c := step 2 0 1 (by decide) (by decide) (by decide)
  simp only [total]
  clear step s v w d
  grind

#print axioms rotate
#print axioms three
end C90.TritCone
