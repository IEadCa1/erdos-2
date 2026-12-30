import Std

/-!
The small ten-word example of FULL_LEVELS.md.  The first part checks the
signed rows after omission, by averaging over the interchangeable positions.
The second excludes any rational mixture of the three-bin counts forced
by the zero entries of the full table. See the note for the reduction from
the agreement entries to these moments, which also holds for real laws.
-/

namespace C90.Ten

-- 0,1,2 denote specific labels, class 3 comprises the seven ordinary ones.
-- A 9 in the first three slots indicates a deleted named label.
abbrev Atom := Nat × List Nat
def named (w : List Nat) (i : Nat) : List Nat :=
  if i=3 then w.drop 3 else
  let x:=w[i]?.getD 9
  if x=9 then [] else [x]

def g (p x y : Nat) : Int :=
  if x%p=y%p then (if x%(2*p)=y%(2*p) then 1 else -1) else 0

def ordinary (p : Nat) : List Nat → Int
  | [] => 0
  | x::xs => (xs.map (g p x)).sum + ordinary p xs

def entry (p i j : Nat) (w : List Nat) : Int :=
  if i=3 then ordinary p (named w 3)
  else ((named w i).map (fun x => ((named w j).map (g p x)).sum)).sum

def pairs : List (Nat × Nat) := [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3),(3,3)]
-- Scores with denominator 21.
def first : List Int := [-21,-21,-3,21,3,3,1]
def other : List Int := [0,0,9,-7,0,-4,3]

def checkRow (M : List Atom) (p : Nat) (target : List Int) : Bool :=
  (pairs.zip target).all fun ((i,j),y) =>
    let value := (M.map fun (s,w) => (s:Int)*entry p i j w).sum
    let count := (M.map fun (s,w) => (s:Int)*entry 8 i j (w.map (fun a => if a=9 then 9 else 0))).sum
    21*value == count*y

def checkAll (M : List Atom) : Bool :=
  checkRow M 1 first && checkRow M 2 other && checkRow M 4 other

def low : List Atom :=
  [(2,[0,1,3,1,1,3,0,0,0,0]),(1,[0,1,1,1,1,3,3,3,3,0])]

def high : List Atom :=
  [(1,[0,1,3,0,0,0,0,1,1,2]),(1,[0,1,3,0,0,0,0,0,2,3]),
   (2,[0,1,2,0,0,0,0,1,3,3]),(1,[0,1,2,0,0,0,0,0,1,3]),
   (1,[0,1,0,0,0,0,2,2,2,3]),(1,[0,0,1,0,0,0,2,2,3,3]),
   (1,[0,2,1,0,0,0,0,0,2,3]),(2,[0,0,1,0,0,0,0,0,2,3]),
   (1,[0,2,0,0,0,1,1,1,2,3]),(1,[0,2,0,0,0,0,1,1,2,3])]

def noZero : List Atom :=
  [(1,[9,0,4,1,1,1,2,2,3,3]),(1,[9,0,2,0,1,3,6,6,6,6]),
   (1,[9,0,2,0,0,1,3,4,4,4])]
def noLight : List Atom :=
  [(1,[0,9,1,0,3,3,5,5,7,7]),(2,[0,9,1,0,0,0,0,3,5,7])]
def noHeavy : List Atom :=
  [(1,[0,1,9,0,0,1,3,5,5,7]),(1,[0,1,9,0,0,1,1,3,3,5]),
   (1,[0,1,9,0,0,0,0,0,3,7])]
def noOrdinary : List Atom :=
  [(4,[0,1,3,0,1,5,5,7,7]),(2,[0,1,5,0,1,3,3,7,7]),
   (1,[0,1,3,0,0,1,5,7,7]),(1,[0,1,3,0,0,1,5,5,7]),
   (1,[0,1,5,0,0,1,3,3,7]),(7,[0,1,3,0,0,0,1,5,7]),
   (2,[0,1,5,0,0,0,1,3,7]),(1,[0,1,3,0,0,0,0,0,7]),
   (2,[0,1,5,0,0,0,0,0,3])]

set_option maxRecDepth 32768
set_option maxHeartbeats 4000000
theorem lowRows : (checkRow low 1 first && checkRow low 2 other) = true := by decide
theorem highRows : (checkRow high 1 other && checkRow high 2 other) = true := by decide
theorem eraseZero : checkAll noZero = true := by decide
theorem eraseLight : checkAll noLight = true := by decide
theorem eraseHeavy : checkAll noHeavy = true := by decide
theorem eraseOrdinary : checkAll noOrdinary = true := by decide

-- Variance of three bins.  All equal is forced at equality.
theorem step (z : Int) : z ≤ z*z := by
  by_cases a : z ≤ 0
  · have u:=Int.mul_nonneg_of_nonpos_of_nonpos a a
    omega
  · have u:=Int.mul_nonneg (show 0≤z by omega) (show 0≤z-1 by omega)
    grind

theorem variance (x y z : Int) :
    0 ≤ 3*(x*x+y*y+z*z)-(x+y+z)*(x+y+z)-(x+y+z)+3*x := by
  have a:=step (y-x)
  have b:=step (z-x)
  have c:=step (y-z)
  have d:=step (z-y)
  grind

structure Bins where
  x : Int
  y : Int
  z : Int
  w : Rat
  pos : 0 ≤ w

def expect (f : Bins → Int) (xs : List Bins) : Rat :=
  (xs.map (fun u => u.w * ((f u : Int) : Rat))).sum

def total (u : Bins) := u.x+u.y+u.z
def totalSq (u : Bins) := total u * total u
def sumSq (u : Bins) := u.x*u.x+u.y*u.y+u.z*u.z

theorem necessary (xs : List Bins) :
    0 ≤ 3*expect sumSq xs - expect totalSq xs - expect total xs + 3*expect Bins.x xs := by
  induction xs with
  | nil => simp [expect] <;> grind
  | cons u l ih =>
    have z := Rat.intCast_nonneg.mpr (variance u.x u.y u.z)
    have hw := Rat.mul_nonneg u.pos z
    simp [expect, totalSq, total, sumSq, Rat.intCast_mul, Rat.intCast_add, Rat.intCast_sub] at ih hw ⊢
    grind

theorem impossible (xs : List Bins) (h1 : expect total xs=4) (h2 : expect totalSq xs=18)
    (h3 : expect sumSq xs=6) (h4 : expect Bins.x xs=1) : False := by
  have h:=necessary xs
  grind

#print axioms lowRows
#print axioms highRows
#print axioms eraseZero
#print axioms eraseLight
#print axioms eraseHeavy
#print axioms eraseOrdinary
#print axioms step
#print axioms variance
#print axioms necessary
#print axioms impossible
end C90.Ten
