import Std

/-!
The four-label case in Section 1 of CLIQUES.md. Check that the mixed
inequality is valid, both matching differences vanish on its equality
cases, and the three affine forms on the full assignments are independent.
The exact dimension of the face is separately computed by clique_tests.py.
-/
namespace C90.Clique

def agree (p x y : Nat) : Int := if x%p=y%p then 1 else 0

def total (p x y z t : Nat) : Int :=
  agree p x y + agree p z t + agree p x z + agree p y t + agree p x t + agree p y z

def slack (x y z t : Nat) : Int := 3 + 3*total 6 x y z t - total 2 x y z t

def first (x y z t : Nat) : Int :=
  agree 2 x y + agree 2 z t - agree 2 x z - agree 2 y t
def second (x y z t : Nat) : Int :=
  agree 2 x y + agree 2 z t - agree 2 x t - agree 2 y z

def check (x y z t : Nat) : Bool :=
  decide (0≤slack x y z t) &&
  (decide (0<slack x y z t) || ((first x y z t == 0) && (second x y z t == 0)))

set_option maxRecDepth 32768
set_option maxHeartbeats 6000000

theorem checked :
    ((List.range 6).all fun x => (List.range 6).all fun y =>
     (List.range 6).all fun z => (List.range 6).all fun t => check x y z t) = true := by
  decide

theorem tight (x y z t : Nat) (hx : x<6) (hy : y<6) (hz : z<6) (ht : t<6) :
    0≤slack x y z t ∧ (slack x y z t=0 → first x y z t=0 ∧ second x y z t=0) := by
  have a := List.all_eq_true.mp checked x (List.mem_range.mpr hx)
  have b := List.all_eq_true.mp a y (List.mem_range.mpr hy)
  have c := List.all_eq_true.mp b z (List.mem_range.mpr hz)
  have d := List.all_eq_true.mp c t (List.mem_range.mpr ht)
  simp [check] at d
  omega

theorem independent (r s t : Rat)
    (h : ∀ i j k l : Fin 6,
      r*(slack i j k l : Rat)+s*(first i j k l : Rat)+t*(second i j k l : Rat)=0) :
    r=0 ∧ s=0 ∧ t=0 := by
  have a := h 0 0 0 0
  have b := h 0 0 1 1
  have c := h 0 1 0 1
  have g : slack 0 0 0 0=15 := by decide
  have j : slack 0 0 1 1=7 := by decide
  have k : slack 0 1 0 1=7 := by decide
  change r*(slack 0 0 0 0 : Rat)+s*(first 0 0 0 0 : Rat)+t*(second 0 0 0 0 : Rat)=0 at a
  change r*(slack 0 0 1 1 : Rat)+s*(first 0 0 1 1 : Rat)+t*(second 0 0 1 1 : Rat)=0 at b
  change r*(slack 0 1 0 1 : Rat)+s*(first 0 1 0 1 : Rat)+t*(second 0 1 0 1 : Rat)=0 at c
  rw [g,show first 0 0 0 0=0 by decide,show second 0 0 0 0=0 by decide] at a
  rw [j,show first 0 0 1 1=2 by decide,show second 0 0 1 1=2 by decide] at b
  rw [k,show first 0 1 0 1= -2 by decide,show second 0 1 0 1=0 by decide] at c
  grind

-- The two identities used when combining child remainders.
def loss (q r : Int) := r*(q-r)
theorem beforeWrap (q u v : Int) :
    loss q u + loss q v - loss q (u+v) = 2*u*v := by
  unfold loss
  grind
theorem afterWrap (q u v : Int) :
    loss q u + loss q v - loss q (u+v-q) = 2*(q-u)*(q-v) := by
  unfold loss
  grind

#print axioms checked
#print axioms tight
#print axioms independent
#print axioms beforeWrap
#print axioms afterWrap
end C90.Clique
