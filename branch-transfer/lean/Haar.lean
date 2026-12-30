import Std

/-!
Exact finite algebra of the residue comparison. No probability model or
numerical log is imported. Rat supplies the coefficients.
-/
namespace C90.Haar

inductive Tree : Nat → Type where
  | tip : Rat → Tree 0
  | fork : Tree d → Tree d → Tree (d+1)

open Tree

def mass : {d : Nat} → Tree d → Rat
  | _, tip r => r
  | _, fork x y => mass x + mass y

def same : {d : Nat} → Tree d → Tree d → Rat
  | _, tip r, tip s => r*s
  | _, fork x y, fork u v => same x u + same y v

-- The next level has twice the coefficient of the preceding level.
def contrasts : {d : Nat} → Tree d → Tree d → Rat
  | _, tip _, tip _ => 0
  | _, fork x y, fork u v =>
      (mass x - mass y)*(mass u - mass v) + 2*(contrasts x u + contrasts y v)

theorem identity {d : Nat} (x y : Tree d) :
    (2:Rat)^d * same x y = mass x * mass y + contrasts x y := by
  induction x with
  | tip x => cases y; simp [mass, same, contrasts,Rat.add_zero]
  | @fork d x y left right =>
    cases ‹Tree (d+1)› with
    | fork u v =>
      have l := left u
      have r := right v
      simp only [mass, same, contrasts]
      rw [Rat.pow_succ]
      grind

def mod4 (p₀ p₁ p₂ p₃ : Rat) := fork (fork (tip p₀) (tip p₂)) (fork (tip p₁) (tip p₃))

theorem four (a b c d u v w z : Rat) :
    4 * (a*u+b*v+c*w+d*z) =
      (a+b+c+d)*(u+v+w+z) + ((a+c)-(b+d))*((u+w)-(v+z)) +
      2*((a-c)*(u-w)+(b-d)*(v-z)) := by
  have h := identity (mod4 a b c d) (mod4 u v w z)
  simp only [mod4, same, mass, contrasts] at h
  grind

-- Signed atoms of a prefix contrast. A missing label contributes zero.
inductive Law (ι : Type) where
  | zero
  | sign (i : ι) (positive : Bool)
  | mix (a : Rat) (h0 : 0 ≤ a) (h1 : a ≤ 1) (x y : Law ι)

open Law
attribute [local simp] Rat.zero_add Rat.add_zero
def val {ι : Type} (f : ι → Rat) : Law ι → Rat
  | zero => 0
  | sign i p => if p then f i else -f i
  | mix a _ _ x y => a * val f x + (1-a)*val f y

def basis {ι : Type} [DecidableEq ι] (j i : ι) : Rat := if i=j then 1 else 0

def pair {ι : Type} [DecidableEq ι] (x y : Law ι) :=
  val (fun i => val (basis i) y) x

theorem valAdd {ι : Type} (x : Law ι) (a b : Rat) (f g : ι → Rat) :
    val (fun i => a*f i + b*g i) x = a*val f x + b*val g x := by
  induction x with
  | zero => simp [val]
  | sign i p => cases p <;> simp [val] <;> grind
  | mix z _ _ _ _ h k => simp only [val,h,k]; grind

theorem valNeg {ι : Type} (x : Law ι) (f : ι → Rat) :
    val (fun i => -(f i)) x = -val f x := by
  induction x with
  | zero => simp [val]
  | sign i p => cases p <;> simp [val]
  | mix z _ _ _ _ h k => simp only [val,h,k]; grind

theorem valZero {ι : Type} (x : Law ι) :
    val (fun _ => 0) x = 0 := by
  induction x <;> simp_all [val]

theorem swap {ι : Type} [DecidableEq ι] (x y : Law ι) : pair x y = pair y x := by
  induction x with
  | zero => simp [pair,val,valZero]
  | sign i p =>
    have eq : (fun j => basis j i) = basis i := by
      funext j
      simp [basis,eq_comm]
    cases p <;> simp [pair,val,eq,valNeg]
  | mix z _ _ _ _ h k =>
    unfold pair at *
    simp only [val, valAdd, h, k]

theorem atomTriple {ι : Type} [DecidableEq ι] (i j k : ι) (p q r : Bool) :
    -1 ≤ pair (sign i p) (sign j q) + pair (sign i p) (sign k r) +
      pair (sign j q) (sign k r) := by
  cases p <;> cases q <;> cases r <;> simp [pair,val,basis] <;> grind

theorem combination (a x y z : Rat) (u : 0 ≤ a) (v : a ≤ 1)
    (h : z ≤ x) (k : z ≤ y) : z ≤ a*x + (1-a)*y := by
  have t := Rat.mul_nonneg u (show 0 ≤ x-z by grind)
  have w := Rat.mul_nonneg (show 0 ≤ 1-a by grind) (show 0 ≤ y-z by grind)
  grind

theorem pairRange {ι : Type} [DecidableEq ι] (x y : Law ι) :
    -1 ≤ pair x y ∧ pair x y ≤ 1 := by
  induction x with
  | zero => simp [pair,val] <;> decide
  | sign i p =>
    induction y with
    | zero => cases p <;> simp [pair,val] <;> decide
    | sign j q => cases p <;> cases q <;> simp [pair,val,basis] <;> grind
    | mix a ha hb s t h k =>
      have l := combination a _ _ _ ha hb h.1 k.1
      have r := combination a _ _ _ ha hb (show (-1:Rat) ≤ -pair (sign i p) s by grind)
        (show (-1:Rat) ≤ -pair (sign i p) t by grind)
      cases p <;> simp [pair,val] at * <;> grind
  | mix a ha hb s t h k =>
    have l := combination a _ _ _ ha hb h.1 k.1
    have r := combination a _ _ _ ha hb (show (-1:Rat) ≤ -pair s y by grind)
      (show (-1:Rat) ≤ -pair t y by grind)
    simp only [pair,val] at *
    grind

theorem triangle {ι : Type} [DecidableEq ι] (x y z : Law ι) :
    -1 ≤ pair x y + pair x z + pair y z := by
  induction x with
  | zero => simpa [pair,val] using (pairRange y z).1
  | sign i p =>
    induction y with
    | zero => simpa [pair,val,valZero] using (pairRange (sign i p) z).1
    | sign j q =>
      induction z with
      | zero => simpa [pair,val,valZero] using (pairRange (sign i p) (sign j q)).1
      | sign k r => exact atomTriple i j k p q r
      | mix a ha hb u v h k =>
        have b := combination a _ _ _ ha hb h k
        rw [swap _ (mix a ha hb u v), swap _ (mix a ha hb u v)]
        rw [swap _ u, swap _ u] at b
        rw [swap _ v, swap _ v] at b
        simp only [pair,val] at *
        grind
    | mix a ha hb u v h k =>
      have b := combination a _ _ _ ha hb h k
      rw [swap _ (mix a ha hb u v)]
      rw [swap _ u, swap _ v] at b
      simp only [pair,val] at *
      grind
  | mix a ha hb u v h k =>
    have b := combination a _ _ _ ha hb h k
    simp only [pair,val] at *
    grind


-- Collapse the last split, or exchange its children in every parent.
def previous : {d : Nat} → Tree (d+1) → Tree d
  | 0, fork (tip a) (tip b) => tip (a+b)
  | _+1, fork a b => fork (previous a) (previous b)

def flipLast : {d : Nat} → Tree (d+1) → Tree (d+1)
  | 0, fork a b => fork b a
  | _+1, fork a b => fork (flipLast a) (flipLast b)

def finalDot : {d : Nat} → Tree (d+1) → Tree (d+1) → Rat
  | 0, fork (tip a) (tip b), fork (tip x) (tip y) => (a-b)*(x-y)
  | _+1, fork a b, fork x y => finalDot a x + finalDot b y

def positive : {d : Nat} → Tree d → Prop
  | _, tip a => 0 ≤ a
  | _, fork x y => positive x ∧ positive y

theorem nonnegSame {d : Nat} {x y : Tree d} (a : positive x) (b : positive y) :
    0 ≤ same x y := by
  induction x with
  | tip x => cases y; exact Rat.mul_nonneg a b
  | fork x y l r =>
    cases ‹Tree (_+1)› with
    | fork u v =>
      simp only [positive] at a b
      exact Rat.add_nonneg (l a.1 b.1) (r a.2 b.2)

theorem positiveSwap {d : Nat} {x : Tree (d+1)} (a : positive x) :
    positive (flipLast x) := by
  induction d with
  | zero => cases x; simp only [positive,flipLast] at *; exact ⟨a.2,a.1⟩
  | succ d h =>
    cases x
    simp only [positive,flipLast] at *
    exact ⟨h a.1,h a.2⟩

theorem siblings {d : Nat} (x y : Tree (d+1)) :
    same (previous x) (previous y) + finalDot x y = 2*same x y ∧
    same (previous x) (previous y) - finalDot x y = 2*same x (flipLast y) := by
  induction d with
  | zero =>
    cases x with
    | fork a b =>
      cases y with
      | fork u v =>
        cases a; cases b; cases u; cases v
        simp only [same,previous,flipLast,finalDot]
        grind
  | succ d h =>
    cases x with
    | fork a b =>
      cases y with
      | fork u v =>
        have p := h a u
        have q := h b v
        simp only [same,previous,flipLast,finalDot]
        grind

theorem siblingCuts {d : Nat} {x y : Tree (d+1)} (a : positive x) (b : positive y) :
    0 ≤ same (previous x) (previous y) + finalDot x y ∧
    0 ≤ same (previous x) (previous y) - finalDot x y := by
  rw [(siblings x y).1,(siblings x y).2]
  have u := nonnegSame a b
  have v := nonnegSame a (positiveSwap b)
  grind

#print axioms siblings
#print axioms siblingCuts

#print axioms identity
#print axioms four
#print axioms swap
#print axioms pairRange
#print axioms triangle
end C90.Haar
