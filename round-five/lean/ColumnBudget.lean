import Std

/-!
Quadratic marginal inequality for every positive rational parameter and
every finite grid. Only positive cells are stored. The theorem "matrix"
takes two listings of the cells (by rows and by columns) with the same
multiset, and checks the corresponding marginal normalizations.
-/
namespace ErdosTwo.ColumnBudget

structure Cell where
  x : Rat
  r : Rat
  c : Rat
  pos : 0 < x
  row : x ≤ r
  col : x ≤ c

def u (z : Cell) := z.x/z.r
def v (z : Cell) := z.x/z.c
theorem facts (z : Cell) :
    0 < u z ∧ u z ≤ 1 ∧ 0 < v z ∧ v z ≤ 1 ∧
    u z*z.r=z.x ∧ v z*z.c=z.x := by
  have p := z.pos
  have a := z.row
  have b := z.col
  have r : 0 < z.r := by grind
  have c : 0 < z.c := by grind
  have U : u z*z.r=z.x := Rat.div_mul_cancel (by grind)
  have V : v z*z.c=z.x := Rat.div_mul_cancel (by grind)
  have hu := Rat.le_of_mul_le_mul_left (a:=u z) (b:=1) (by grind) r
  have hv := Rat.le_of_mul_le_mul_left (a:=v z) (b:=1) (by grind) c
  have pu : 0 < u z := by
    apply Classical.byContradiction
    intro h
    have := Rat.mul_nonneg (show 0 ≤ -(u z) by grind) (show 0 ≤ z.r by grind)
    grind
  have pv : 0 < v z := by
    apply Classical.byContradiction
    intro h
    have := Rat.mul_nonneg (show 0 ≤ -(v z) by grind) (show 0 ≤ z.c by grind)
    grind
  exact ⟨pu,hu,pv,hv,U,V⟩

theorem square (a : Rat) : 0 ≤ a*a := by
  by_cases h : 0 ≤ a
  · exact Rat.mul_nonneg h h
  · have k := Rat.mul_nonneg (show 0 ≤ -a by grind) (show 0 ≤ -a by grind)
    grind

def total {α : Type} (f : α → Rat) (xs : List α) : Rat := (xs.map f).sum

@[simp] theorem nilTotal {α : Type} (f : α → Rat) : total f [] = 0 := by
  simp [total]

@[simp] theorem addTotal {α : Type} (f : α → Rat) (x : α) (xs : List α) :
    total f (x::xs) = f x + total f xs := by
  simp [total]

theorem appendTotal {α : Type} (f : α → Rat) (a b : List α) :
    total f (a++b) = total f a + total f b := by
  simp [total]

theorem nonnegative (xs : List Cell) : 0 ≤ total v xs := by
  induction xs with
  | nil => simp
  | cons a xs ih =>
    have h := (facts a).2.2.1
    rw [addTotal]
    grind

theorem member (xs : List Cell) (a : Cell) (h : a ∈ xs) : v a ≤ total v xs := by
  obtain ⟨l,r,e⟩ := List.append_of_mem h
  rw [e,appendTotal,addTotal]
  have := nonnegative l
  have := nonnegative r
  grind

theorem permTotal (f : Cell → Rat) (l r : List Cell) (p : l.Perm r) :
    total f l = total f r := by
  induction p with
  | nil => rfl
  | cons x h ih => simp [ih]
  | swap x y l => simp; grind
  | trans p q a b => exact a.trans b

def sums (axis : Cell → Rat) (xs : List Cell) :=
  ∀ z ∈ xs, axis z = total Cell.x xs

theorem scaleSum (xs : List Cell) (f : Cell → Rat) (w : Rat)
    (h : ∀ z ∈ xs, w*f z=z.x) :
    w*total f xs = total Cell.x xs := by
  induction xs with
  | nil => simp
  | cons z xs ih =>
    have a := h z (by simp)
    have b := ih (fun j hj => h j (by simp [hj]))
    rw [addTotal,addTotal]
    grind

theorem massPos (xs : List Cell) (h : xs ≠ []) :
    0 < total Cell.x xs := by
  induction xs with
  | nil => contradiction
  | cons x xs ih =>
    have a := x.pos
    by_cases e : xs = []
    · rw [e,addTotal,nilTotal]; grind
    · have := ih e
      rw [addTotal]; grind

theorem unit (xs : List Cell) (f axis : Cell → Rat)
    (eq : ∀ z, f z * axis z = z.x) (ok : sums axis xs) :
    total f xs ≤ 1 := by
  by_cases h : xs=[]
  · rw [h,nilTotal]; grind
  · have mul := scaleSum xs f (total Cell.x xs) (by
      intro z hz
      rw [← ok z hz]
      have := eq z
      grind)
    apply Rat.le_of_mul_le_mul_left _ (massPos xs h)
    grind

theorem rowTotals (rs : List (List Cell)) (ok : ∀ xs ∈ rs, sums Cell.r xs) :
    total u rs.flatten ≤ (rs.length : Rat) := by
  induction rs with
  | nil => simp
  | cons x xs ih =>
    have h := unit x u Cell.r (fun z => (facts z).2.2.2.2.1) (ok x (by simp))
    have f := ih (fun y hy => ok y (by simp [hy]))
    rw [List.flatten_cons,appendTotal,List.length_cons]
    grind

def mass2 (xs : List Cell) := (total Cell.x xs)^2

theorem oneProduct (xs : List Cell) (axis : Cell → Rat) (k : Rat)
    (mask : ∀ z ∈ xs, axis z = k) :
    total (fun z => z.x * axis z) xs = (total Cell.x xs)*k := by
  induction xs with
  | nil => simp
  | cons y ys ih =>
    have w := ih (fun z h => mask z (by simp [h]))
    rw [addTotal,addTotal,mask y (by simp)]
    grind

theorem totalSquares (ss : List (List Cell)) (axis : Cell → Rat)
    (ok : ∀ xs ∈ ss, sums axis xs) :
    total (fun z => z.x * axis z) ss.flatten = total mass2 ss := by
  induction ss with
  | nil => simp
  | cons x xs ih =>
    have h := oneProduct x axis (total Cell.x x) (ok x (by simp))
    have e := ih (fun y hy => ok y (by simp [hy]))
    have r : mass2 x = (total Cell.x x)^2 := rfl
    rw [List.flatten_cons,appendTotal,addTotal,h,e]
    grind

def cell2 (z : Cell) := z.x^2

section Parameter

-- The factors of t have been cleared. This makes the denominator
-- of the new price t times the denominator in the research note.
def wt (t : Rat) := (2*t+1)*(1+t)^2
def loadT (t : Rat) (z : Cell) := (2*t+1)*z.r+t*(1+t)*z.c-t*z.x
def bill (t : Rat) (z : Cell) := z.x / loadT t z
def charge (t : Rat) (z : Cell) := wt t * bill t z - u z
def work (t : Rat) (z : Cell) := z.x * loadT t z

theorem positiveLoad (t : Rat) (ht : 0 < t) (z : Cell) : 0 < loadT t z := by
  have p := z.pos
  have r := z.row
  have c := z.col
  have a := Rat.mul_pos ht p
  have b := Rat.mul_nonneg (show 0 ≤ t by grind) (show 0 ≤ z.r-z.x by grind)
  have e := Rat.mul_pos (Rat.mul_pos ht (show 0 < 1+t by grind)) (show 0 < z.c by grind)
  unfold loadT
  grind

theorem repr (t : Rat) (ht : 0 < t) (z : Cell) :
    bill t z*((2*t+1)*v z+t*(1+t-v z)*u z)=u z*v z := by
  obtain ⟨_,_,_,_,U,V⟩ := facts z
  have p := positiveLoad t ht z
  have W : bill t z*loadT t z=z.x := Rat.div_mul_cancel (by grind)
  let D := (2*t+1)*v z+t*(1+t-v z)*u z
  have first := congrArg (fun a : Rat => a*v z*(2*t+1)) U
  have second := congrArg (fun a : Rat => a*u z*t*(1+t)) V
  have a : D*z.x=u z*v z*loadT t z := by
    unfold loadT
    grind
  have h1 := congrArg (fun x : Rat => x*bill t z) a
  have h2 := congrArg (fun x : Rat => x*D) W
  have e : loadT t z*(bill t z*D)=loadT t z*(u z*v z) := by grind
  have h3 := Rat.le_of_mul_le_mul_left (a:=bill t z*D) (b:=u z*v z) (by grind) p
  have h4 := Rat.le_of_mul_le_mul_left (b:=bill t z*D) (a:=u z*v z) (by grind) p
  grind

theorem factorPos (t x y : Rat) (ht : 0 < t) (hx : 0 < x) (hy : 0 < y) (hy1 : y ≤ 1) :
    0 < (2*t+1)*y+t*(1+t-y)*x := by
  have a := Rat.mul_pos (show 0 < 2*t+1 by grind) hy
  have b := Rat.mul_pos (Rat.mul_pos ht (show 0 < 1+t-y by grind)) hx
  grind

theorem smallEntry (t x y f m : Rat) (ht : 0 < t) (hx : 0 < x)
    (hy : 0 < y) (hy1 : y ≤ 1) (hf : f*((2*t+1)*y+t*(1+t-y)*x)=x*y)
    (hm : 0 ≤ m) (hmy : y+m ≤ 1) :
    (t+m)*(wt t*f-x) ≤ t*(2*t+1)*y := by
  let a := (2*t+1)*y
  let b := (1+t-y)*x
  have D := factorPos t x y ht hx hy hy1
  have s := Rat.mul_nonneg (show 0 ≤ t by grind) (square (a-b))
  have p := congrArg (fun w : Rat => (1+t-y)*(2*t+1)*(1+t)^2*w) hf
  have base : (1+t-y)*(wt t*f-x) ≤ t*(2*t+1)*y := by
    apply Rat.le_of_mul_le_mul_left _ D
    unfold wt
    grind
  by_cases hv : 0 ≤ wt t*f-x
  · have r := Rat.mul_nonneg (show 0 ≤ (1+t-y)-(t+m) by grind) hv
    grind
  · have q := Rat.mul_pos (Rat.mul_pos ht (show 0 < 2*t+1 by grind)) hy
    have r := Rat.mul_nonneg (show 0 ≤ t+m by grind) (show 0 ≤ x-wt t*f by grind)
    grind

theorem bigEntry (t x y f : Rat) (ht : 0 < t) (hx : 0 < x) (hu : x ≤ 1)
    (hy : 1 ≤ 2*y) (hv : y ≤ 1)
    (hf : f*((2*t+1)*y+t*(1+t-y)*x)=x*y) :
    (t+y)*(wt t*f-x) ≤ (2*t+1)*(1+t)*y-(t+y) := by
  let D := (2*t+1)*y+t*(1+t-y)*x
  let v := (2*t+1)*y
  have d := factorPos t x y ht hx (by grind) hv
  have a := Rat.mul_nonneg (Rat.mul_nonneg (show 0 ≤ t by grind)
    (show 0 ≤ 1+t-y by grind)) (show 0 ≤ 1-x by grind)
  have b : D ≤ (1+t)*(t+y) := by grind
  have e := Rat.mul_nonneg (show 0 ≤ t by grind) (show 0 ≤ 2*y-1 by grind)
  have a' := Rat.mul_nonneg (show 0 ≤ v-(t+y) by grind)
    (show 0 ≤ v+t+y by grind)
  have p := Rat.mul_nonneg (show 0 ≤ 1+t by grind) a'
  have h := Rat.mul_nonneg (show 0 ≤ t+y by grind)
    (show 0 ≤ (1+t)*(t+y)-D by grind)
  have z := Rat.mul_nonneg (show 0 ≤ 1-x by grind)
    (show 0 ≤ (1+t)*v*v-(t+y)*D by grind)
  have j := congrArg (fun w : Rat => (t+y)*(2*t+1)*(1+t)^2*w) hf
  apply Rat.le_of_mul_le_mul_left _ d
  unfold wt
  grind

theorem lightSum (t m : Rat) (ht : 0 < t) (hm : 0 ≤ m)
    (xs : List Cell) (h : ∀ z ∈ xs, v z+m ≤ 1) :
    (t+m)*total (charge t) xs ≤ t*(2*t+1)*total v xs := by
  induction xs with
  | nil => simp
  | cons z xs ih =>
    obtain ⟨p,_,q,r,_⟩ := facts z
    have a : (t+m)*charge t z ≤ t*(2*t+1)*v z :=
      smallEntry t (u z) (v z) (bill t z) m ht p q r (repr t ht z) hm (h z (by simp))
    have b := ih (fun k hk => h k (by simp [hk]))
    rw [addTotal,addTotal]
    grind

theorem columnT (t : Rat) (ht : 0 < t) (xs : List Cell) (h : total v xs ≤ 1) :
    total (charge t) xs ≤ 2*t := by
  have w := Rat.mul_pos ht (show 0 < 2*t+1 by grind)
  have use := Rat.mul_le_mul_of_nonneg_left h (show 0 ≤ t*(2*t+1) by grind)
  by_cases bad : ∃ z ∈ xs, 1 ≤ 2*v z
  · obtain ⟨z,hz,large⟩ := bad
    obtain ⟨l,r,e⟩ := List.append_of_mem hz
    rw [e,appendTotal,addTotal] at h use ⊢
    obtain ⟨p,u1,q,v1,_⟩ := facts z
    have a : (t+v z)*charge t z ≤ (2*t+1)*(1+t)*v z-(t+v z) :=
      bigEntry t (u z) (v z) (bill t z) ht p u1 large v1 (repr t ht z)
    have b := lightSum t (v z) ht (by grind) (l++r) (by
      intro y hy
      have g := member (l++r) y hy
      rw [appendTotal] at g
      grind)
    rw [appendTotal,appendTotal] at b
    apply Rat.le_of_mul_le_mul_left _ (show 0 < t+v z by grind)
    grind
  · have a := lightSum t (1/2) ht (by grind) xs (by
      intro y hy
      have f : ¬1≤2*v y := fun q => bad ⟨y,hy,q⟩
      grind)
    apply Rat.le_of_mul_le_mul_left _ (show 0 < t+1/2 by grind)
    grind


theorem colSumT (t : Rat) (ht : 0 < t) (xs : List Cell) (h : total v xs ≤ 1) :
    wt t * total (bill t) xs ≤ total u xs + 2*t := by
  have a : wt t * total (bill t) xs - total u xs = total (charge t) xs := by
    clear h
    induction xs with
    | nil => simp; grind
    | cons z xs ih =>
      have e : charge t z = wt t*bill t z-u z := rfl
      rw [addTotal,addTotal,addTotal]
      grind
  have := columnT t ht xs h
  grind

theorem gridT (t : Rat) (ht : 0 < t) (cs : List (List Cell))
    (h : ∀ xs ∈ cs, total v xs ≤ 1) :
    wt t*total (bill t) cs.flatten ≤ total u cs.flatten + 2*t*(cs.length : Rat) := by
  induction cs with
  | nil => simp; grind
  | cons xs cs ih =>
    have a := colSumT t ht xs (h xs (by simp))
    have b := ih (fun x hx => h x (by simp [hx]))
    simp only [List.flatten_cons,appendTotal,List.length_cons]
    grind

theorem youngT (t : Rat) (ht : 0 < t) (z : Cell) (k : Rat) :
    2*k*z.x ≤ work t z + k^2 * bill t z := by
  have h := positiveLoad t ht z
  have e : bill t z * loadT t z = z.x := Rat.div_mul_cancel (by grind)
  have p := Rat.mul_nonneg (show 0 ≤ z.x by have := z.pos; grind)
    (square (loadT t z-k))
  have q := congrArg (fun w : Rat => w*k^2) e
  unfold work
  apply Rat.le_of_mul_le_mul_left _ h
  grind

theorem sumYoung (t : Rat) (ht : 0 < t) (xs : List Cell) (k : Rat) :
    2*k*total Cell.x xs ≤ total (work t) xs + k^2*total (bill t) xs := by
  induction xs with
  | nil => simp; grind
  | cons z xs ih =>
    have := youngT t ht z k
    rw [addTotal,addTotal,addTotal]
    grind

theorem collectT (t : Rat) (ht : 0 < t) (cs : List (List Cell)) (rows : Rat)
    (cols : ∀ xs ∈ cs, total v xs ≤ 1)
    (lines : total u cs.flatten ≤ rows)
    (hp : 0 < rows + 2*t*(cs.length : Rat)) :
    wt t*(total Cell.x cs.flatten)^2 ≤
      (rows + 2*t*(cs.length : Rat))*total (work t) cs.flatten := by
  let D := rows+2*t*(cs.length : Rat)
  let s := total Cell.x cs.flatten
  let k := wt t*s/D
  have w : 0 < wt t := by
    have p := Rat.mul_pos (show 0 < 1+t by grind) (show 0 < 1+t by grind)
    have q := Rat.mul_pos (show 0 < 2*t+1 by grind) p
    unfold wt
    grind
  have h1 : wt t*total (bill t) cs.flatten ≤ D := by
    have := gridT t ht cs cols
    grind
  have h2 : k*D=wt t*s := Rat.div_mul_cancel (by grind)
  have r := Rat.mul_le_mul_of_nonneg_left h1 (square k)
  have a : 2*k*s ≤ total (work t) cs.flatten + k^2*total (bill t) cs.flatten :=
    sumYoung t ht _ k
  have q := Rat.mul_le_mul_of_nonneg_left a (show 0 ≤ wt t by grind)
  have b := congrArg (fun z : Rat => z*k) h2
  have c : k*s ≤ total (work t) cs.flatten := by
    apply Rat.le_of_mul_le_mul_left _ w
    grind
  have d := Rat.mul_le_mul_of_nonneg_left c (show 0 ≤ D by grind)
  have e := congrArg (fun z : Rat => z*s) h2
  grind

theorem expandT (t : Rat) (xs : List Cell) :
    total (work t) xs =
      (2*t+1)*total (fun z => z.x*z.r) xs +
        t*(1+t)*total (fun z => z.x*z.c) xs -t*total cell2 xs := by
  induction xs with
  | nil => simp; grind
  | cons z xs ih =>
    have e : work t z = (2*t+1)*(z.x*z.r)+t*(1+t)*(z.x*z.c)-t*cell2 z := by
      unfold work loadT cell2
      grind
    simp only [addTotal]
    grind

-- The two flattened lists contain the same positive cells with
-- multiplicity. Empty rows and empty columns are permitted.
theorem matrix (t : Rat) (ht : 0 < t) (rs cs : List (List Cell))
    (same : rs.flatten.Perm cs.flatten)
    (rowSums : ∀ xs ∈ rs, sums Cell.r xs)
    (colSums : ∀ xs ∈ cs, sums Cell.c xs)
    (dims : 0 < (rs.length : Rat) + 2*t*(cs.length : Rat)) :
    (2*t+1)*(1+t)^2*(total Cell.x cs.flatten)^2 ≤
      ((rs.length : Rat) + 2*t*(cs.length : Rat))*
        ((2*t+1)*total mass2 rs+t*(1+t)*total mass2 cs-t*total cell2 cs.flatten) := by
  have colNormalized : ∀ xs ∈ cs, total v xs ≤ 1 := by
    intro xs hx
    exact unit xs v Cell.c (fun z => (facts z).2.2.2.2.2) (colSums xs hx)
  have rowNormalized := rowTotals rs rowSums
  rw [permTotal u _ _ same] at rowNormalized
  have base := collectT t ht cs _ colNormalized rowNormalized dims
  have original := totalSquares rs Cell.r rowSums
  rw [permTotal _ _ _ same] at original
  rw [expandT, original, totalSquares cs Cell.c colSums] at base
  exact base

theorem matrixOne (rs cs : List (List Cell))
    (same : rs.flatten.Perm cs.flatten)
    (rowSums : ∀ xs ∈ rs, sums Cell.r xs)
    (colSums : ∀ xs ∈ cs, sums Cell.c xs)
    (dims : 0 < (rs.length : Rat) + 2*(cs.length : Rat)) :
    12*(total Cell.x cs.flatten)^2 ≤
      ((rs.length : Rat) + 2*(cs.length : Rat))*
        (3*total mass2 rs+2*total mass2 cs-total cell2 cs.flatten) := by
  have h := matrix 1 (by grind) rs cs same rowSums colSums (by grind)
  grind

end Parameter
end ErdosTwo.ColumnBudget
