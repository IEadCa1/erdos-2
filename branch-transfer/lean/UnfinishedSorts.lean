import Std

/-!
Two obstructions in UNFINISHED_SORTS.md, including the impossibility of
arbitrarily long continuations. The larger enumeration with integer reserves
is checked separately by unfinished_sorts.py.
-/
namespace C90.UnfinishedSorts

inductive Route {α : Type} (op : α → α → α → α → Prop) :
    List α → List α → Prop
  | same (x) : Route op x x
  | perm {x y} : x.Perm y → Route op x y
  | merge {a b c d} : op a b c d → Route op [a,b] [c,d]
  | join {x y u v} : Route op x y → Route op u v → Route op (x++u) (y++v)
  | trans {x y z} : Route op x y → Route op y z → Route op x z

variable {α : Type}

def wt (f : α → Nat) (x : List α) := (x.map f).sum

theorem permWt (f : α → Nat) {x y : List α} (p : x.Perm y) : wt f x = wt f y := by
  induction p with
  | nil => rfl
  | cons _ _ ih => simp only [wt, List.map_cons, List.sum_cons] at *; omega
  | swap => simp only [wt, List.map_cons, List.sum_cons]; omega
  | trans _ _ ih sh => exact ih.trans sh

theorem noDrop (op : α → α → α → α → Prop) (f : α → Nat)
    (step : ∀ a b c d, op a b c d → f a + f b ≤ f c + f d)
    {x y : List α} (h : Route op x y) : wt f x ≤ wt f y := by
  induction h with
  | same => exact Nat.le_refl _
  | perm p => rw [permWt f p]; exact Nat.le_refl _
  | merge h => simpa [wt] using step _ _ _ _ h
  | join _ _ ih sh =>
      simp only [wt, List.map_append, List.sum_append] at *
      exact Nat.add_le_add ih sh
  | trans _ _ ih sh => exact Nat.le_trans ih sh

abbrev J := Fin 8
abbrev Grid := J × J

inductive Compare : Grid → Grid → Grid → Grid → Prop
  | row (x a b : J) : Compare (x,a) (x,b) (x,a &&& b) (x,a ||| b)
  | col (y a b : J) : Compare (a,y) (b,y) (a &&& b,y) (a ||| b,y)

def score (z : Grid) : Nat :=
  let x := z.1.val
  let y := z.2.val
  if x = 0 then 0
  else if x = 7 then y%2 + (y/2)%2 + (y/4)%2
  else if x = 1 ∨ x = 2 ∨ x = 4 then
    let m := 7 - 4/x
    if y &&& m = m then 1 else 0
  else (if (7-x) &&& y > 0 then 1 else 0) + (if y &&& x = x then 1 else 0)

set_option maxHeartbeats 30000000 in
theorem gridRule : ∀ x a b : J,
    score (x,a) + score (x,b) ≤ score (x,a &&& b) + score (x,a ||| b) ∧
    score (a,x) + score (b,x) ≤ score (a &&& b,x) + score (a ||| b,x) := by
  decide +kernel

theorem gridRise (a b c d : Grid) (h : Compare a b c d) :
    score a + score b ≤ score c + score d := by
  cases h with
  | row x u v => exact (gridRule x u v).1
  | col x u v => exact (gridRule x u v).2

def start : List Grid := [(1,1),(1,2),(1,4),(2,4),(4,2),(4,4),(2,1),(4,1),(2,2)]
def partialGrid : List Grid := [(1,0),(1,3),(0,4),(3,4),(4,0),(4,6),(0,1),(6,1),(2,2)]
def finish : List Grid := [(0,0),(0,0),(0,0),(0,0),(0,7),(0,7),(7,0),(7,0),(7,7)]

theorem fourMerges : Route Compare start partialGrid := by
  exact .join (.merge (.row 1 1 2))
    (.join (.merge (.col 4 1 2)) (.join (.merge (.row 4 2 4))
      (.join (.merge (.col 1 2 4)) (.same [(2,2)]))))

theorem noCompletion : ¬ Route Compare partialGrid finish := by
  intro h
  have bad := noDrop Compare score gridRise h
  exact (by decide : ¬ wt score partialGrid ≤ wt score finish) bad

theorem gridCosts : wt score start = 0 ∧ wt score partialGrid = 4 ∧ wt score finish = 3 := by
  decide

#print axioms fourMerges
#print axioms noCompletion
#print axioms gridCosts



abbrev K := Fin 4
abbrev Box := K × K × K

inductive Cut : Box → Box → Box → Box → Prop
  | x (y z a b : K) : Cut (a,y,z) (b,y,z) (a &&& b,y,z) (a ||| b,y,z)
  | y (x z a b : K) : Cut (x,a,z) (x,b,z) (x,a &&& b,z) (x,a ||| b,z)
  | z (x y a b : K) : Cut (x,y,a) (x,y,b) (x,y,a &&& b) (x,y,a ||| b)

def faces (u : Box) : Nat :=
  let (x,y,z) := u
  min 2 ((if x &&& 1 = 1 ∧ y &&& 1 = 1 ∧ z = 3 then 1 else 0) +
    (if x &&& 2 = 2 ∧ y = 3 ∧ z &&& 1 = 1 then 1 else 0) +
    (if x = 3 ∧ y &&& 2 = 2 ∧ z &&& 2 = 2 then 1 else 0))

set_option maxHeartbeats 30000000 in
theorem boxRule : ∀ i j a b : K,
    faces (a,i,j) + faces (b,i,j) ≤ faces (a &&& b,i,j) + faces (a ||| b,i,j) ∧
    faces (i,a,j) + faces (i,b,j) ≤ faces (i,a &&& b,j) + faces (i,a ||| b,j) ∧
    faces (i,j,a) + faces (i,j,b) ≤ faces (i,j,a &&& b) + faces (i,j,a ||| b) := by
  decide +kernel

theorem boxRise (a b c d : Box) (h : Cut a b c d) :
    faces a + faces b ≤ faces c + faces d := by
  cases h with
  | x i j u v => exact (boxRule i j u v).1
  | y i j u v => exact (boxRule i j u v).2.1
  | z i j u v => exact (boxRule i j u v).2.2

def rawBox : List Box := [(1,1,1),(1,1,2),(2,1,1),(2,2,1),(1,2,2),(2,2,2),(1,2,1),(2,1,2)]
def midBox : List Box := [(1,1,0),(1,1,3),(2,0,1),(2,3,1),(0,2,2),(3,2,2),(1,2,1),(2,1,2)]
def endBox : List Box := [(0,0,0),(0,0,3),(0,3,0),(0,3,3),(3,0,0),(3,0,3),(3,3,0),(3,3,3)]

theorem threeMerges : Route Cut rawBox midBox := by
  exact .join (.merge (.z 1 1 1 2))
    (.join (.merge (.y 2 1 1 2))
     (.join (.merge (.x 2 2 1 2)) (.same [(1,2,1),(2,1,2)])))

theorem blockedBox : ¬ Route Cut midBox endBox := by
  intro h
  exact (by decide : ¬ wt faces midBox ≤ wt faces endBox) (noDrop Cut faces boxRise h)

theorem boxCosts : wt faces rawBox = 0 ∧ wt faces midBox = 3 ∧ wt faces endBox = 2 := by
  decide

#print axioms threeMerges
#print axioms blockedBox
#print axioms boxCosts
end C90.UnfinishedSorts
