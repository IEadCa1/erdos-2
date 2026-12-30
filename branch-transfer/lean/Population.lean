import Std

/-!
Fixed-population decision for three words at any finite sequence of levels.
The states are A (all together), the three one-pair states and Z (all apart).
All integer counts of fractional interest are constrained to be nonnegative.
This file proves the flow criterion. Realizing the refinements by digits is
the separate construction in the note.
-/

namespace C90.Population

structure Counts where
  ab : Int
  ac : Int
  bc : Int
deriving Repr

structure Level where
  binary : Bool
  next : Counts
deriving Repr

def mass (p : Counts) := p.ab+p.ac+p.bc

def together (p : Counts) (x : Int) : Prop :=
  0 ≤ x ∧ x ≤ p.ab ∧ x ≤ p.ac ∧ x ≤ p.bc

def decreases (p n : Counts) : Prop :=
  n.ab ≤ p.ab ∧ n.ac ≤ p.ac ∧ n.bc ≤ p.bc

-- u, v, w are the amounts sent directly from A to the three pair states.
-- The residual in any pair stays there or moves to Z. At binary levels
-- the whole amount leaving A has to go to a pair.
def flow (p : Counts) (l : Level) (x y : Int) : Prop :=
  together p x ∧ 0 ≤ y ∧ ∃ u v w : Int,
    0 ≤ u ∧ 0 ≤ v ∧ 0 ≤ w ∧
    y+u+v+w ≤ x ∧ (l.binary = true → y+u+v+w = x) ∧
    y+u ≤ l.next.ab ∧ l.next.ab ≤ p.ab-x+y+u ∧
    y+v ≤ l.next.ac ∧ l.next.ac ≤ p.ac-x+y+v ∧
    y+w ≤ l.next.bc ∧ l.next.bc ≤ p.bc-x+y+w

-- Test the interval in (1) of MEMORY.md after eliminating the flows.
def legal (p : Counts) (l : Level) (x y : Int) : Prop :=
  together p x ∧ together l.next y ∧ decreases p l.next ∧ y ≤ x ∧
  2*x + mass l.next ≤ 2*y + mass p ∧
  x+l.next.ab+l.next.ac ≤ y+p.ab+p.ac ∧
  x+l.next.ab+l.next.bc ≤ y+p.ab+p.bc ∧
  x+l.next.ac+l.next.bc ≤ y+p.ac+p.bc ∧
  (l.binary = true → x+2*y ≤ mass l.next)

theorem intervals (a b c A B C t : Int) (ha : a ≤ A) (hb : b ≤ B)
    (hc : c ≤ C) (lo : a+b+c ≤ t) (hi : t ≤ A+B+C) :
    ∃ u v w : Int, a ≤ u ∧ u ≤ A ∧ b ≤ v ∧ v ≤ B ∧
      c ≤ w ∧ w ≤ C ∧ u+v+w=t := by
  let u := min A (t-b-c)
  let v := min B (t-u-c)
  refine ⟨u,v,t-u-v,?_⟩
  dsimp [u,v]
  omega

theorem characterized (p : Counts) (l : Level) (x y : Int) :
    flow p l x y ↔ legal p l x y := by
  constructor
  · rintro ⟨old,hy,u,v,w,h1,h2,h3,h4,h5,h6,h7,h8,h9,h10,h11⟩
    unfold legal together decreases mass
    unfold together at old
    by_cases hb : l.binary = true <;> simp [hb] at h5 ⊢ <;> omega
  · rintro ⟨old,next,mono,yx,total,ab,ac,bc,bin⟩
    refine ⟨old,next.1,?_⟩
    unfold together at old next
    unfold decreases at mono
    unfold mass at total bin
    let a := max 0 (x+l.next.ab-y-p.ab)
    let b := max 0 (x+l.next.ac-y-p.ac)
    let c := max 0 (x+l.next.bc-y-p.bc)
    have lo : a+b+c ≤ x-y := by
      dsimp [a,b,c]
      omega
    let t := min (x-y) (l.next.ab+l.next.ac+l.next.bc-3*y)
    have ha : a ≤ l.next.ab-y := by dsimp [a]; omega
    have hb : b ≤ l.next.ac-y := by dsimp [b]; omega
    have hc : c ≤ l.next.bc-y := by dsimp [c]; omega
    obtain ⟨u,v,w,hu,hu',hv,hv',hw,hw',hs⟩ :=
      intervals a b c (l.next.ab-y) (l.next.ac-y) (l.next.bc-y) t ha hb hc
        (by dsimp [t]; omega) (by dsimp [t]; omega)
    refine ⟨u,v,w,?_⟩
    dsimp [a,b,c] at hu hv hw
    dsimp [t] at hs
    by_cases hbit : l.binary = true <;> simp [hbit] at bin ⊢ <;> omega

-- The all-distinct amount cannot decrease. In particular its nonnegativity
-- follows from the initial state and does not need a separate test later.
theorem distinct (p : Counts) (l : Level) (q x y : Int) (h : flow p l x y) :
    q-mass p+2*x ≤ q-mass l.next+2*y := by
  have k := (characterized p l x y).mp h
  unfold legal at k
  omega

def least (p n : Counts) (x : Int) : Int :=
  max 0 (max ((2*x+mass n-mass p+1)/2)
    (max (x+n.ab+n.ac-p.ab-p.ac)
    (max (x+n.ab+n.bc-p.ab-p.bc) (x+n.ac+n.bc-p.ac-p.bc))))

-- Starting with less common mass gives a new feasible transition to no
-- more common mass than would have been needed by any competing path.
theorem greedy (p : Counts) (l : Level) (x a b : Int)
    (hx : 0 ≤ x) (ha : x ≤ a) (h : legal p l a b) :
    legal p l x (least p l.next x) ∧ least p l.next x ≤ b := by
  unfold legal together decreases mass at h
  unfold legal together decreases least mass
  by_cases hbit : l.binary = true <;> simp [hbit] at h ⊢ <;> omega

def possible : Counts → Int → List Level → Prop
  | _,_,[] => True
  | p,x,l::ls => ∃ y : Int, flow p l x y ∧ possible l.next y ls

def accepts : Counts → Int → List Level → Prop
  | _,_,[] => True
  | p,x,l::ls => legal p l x (least p l.next x) ∧
                  accepts l.next (least p l.next x) ls

theorem sufficient (ls : List Level) (p : Counts) (x : Int)
    (h : accepts p x ls) : possible p x ls := by
  induction ls generalizing p x with
  | nil => trivial
  | cons l ls ih =>
    rw [accepts] at h
    rw [possible]
    exact ⟨_,(characterized p l x _).mpr h.1,ih _ _ h.2⟩

theorem necessary (ls : List Level) (p : Counts) (x a : Int)
    (hx : 0 ≤ x) (ha : x ≤ a) (h : possible p a ls) : accepts p x ls := by
  induction ls generalizing p x a with
  | nil => trivial
  | cons l ls ih =>
    rw [possible] at h
    obtain ⟨y,step,tail⟩ := h
    have g := greedy p l x a y hx ha ((characterized p l a y).mp step)
    rw [accepts]
    exact ⟨g.1,ih _ _ y g.1.2.1.1 g.2 tail⟩

theorem decision (q : Nat) (ls : List Level) :
    accepts ⟨q,q,q⟩ q ls ↔ possible ⟨q,q,q⟩ q ls :=
  ⟨sufficient ls _ _, necessary ls _ _ q (by omega) (by omega)⟩

#print axioms intervals
#print axioms characterized
#print axioms distinct
#print axioms greedy
#print axioms decision

end C90.Population
