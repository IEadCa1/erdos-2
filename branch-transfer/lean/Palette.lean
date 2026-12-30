import Std

/-!
Rational simplex algebra and the fee for missing colors. These statements
do not require any claim of independence for the real covering system.
See COLORS.md for the passage to a particular positive matrix.
-/
namespace C90.Palette

structure Color where
  x : Rat
  y : Rat
  z : Rat
  hx : 0≤x
  hy : 0≤y
  hz : 0≤z
  full : x+y+z≤1

def mass (a : Color) := a.x+a.y+a.z
def missing (a : Color) := 1-mass a
def same (a b : Color) := a.x*b.x+a.y*b.y+a.z*b.z
def dot (a b : Color) := (3*same a b-mass a*mass b)/2

theorem nonnegative (a b : Color) : 0≤same a b := by
  have x:=Rat.mul_nonneg a.hx b.hx
  have y:=Rat.mul_nonneg a.hy b.hy
  have z:=Rat.mul_nonneg a.hz b.hz
  unfold same
  grind

theorem vacancy (a : Color) : 0≤missing a ∧ missing a≤1 := by
  have x:=a.hx
  have y:=a.hy
  have z:=a.hz
  have t:=a.full
  unfold missing mass
  grind

theorem diagonal (a : Color) : dot a a≤mass a*mass a ∧ mass a*mass a≤mass a := by
  have x:=Rat.mul_nonneg a.hx a.hy
  have y:=Rat.mul_nonneg a.hy a.hz
  have z:=Rat.mul_nonneg a.hz a.hx
  have h:=vacancy a
  unfold missing mass at h
  have t:=Rat.mul_nonneg (show 0≤a.x+a.y+a.z by grind)
      (show 0≤1-(a.x+a.y+a.z) by grind)
  unfold dot same mass
  grind

theorem pair (a b : Color) : 0≤1+2*dot a b := by
  have ha:=vacancy a
  have hb:=vacancy b
  unfold missing at ha hb
  have h:=Rat.mul_nonneg (show 0≤mass a by grind) (show 0≤1-mass b by grind)
  have f:=nonnegative a b
  unfold dot
  grind

def fill (a : Color) : Color where
  x := a.x+missing a/3
  y := a.y+missing a/3
  z := a.z+missing a/3
  hx := by have h:=a.hx; have q:=vacancy a; grind
  hy := by have h:=a.hy; have q:=vacancy a; grind
  hz := by have h:=a.hz; have q:=vacancy a; grind
  full := by unfold missing mass; grind

theorem fillMass (a : Color) : mass (fill a)=1 := by
  simp only [mass,fill,missing]
  grind

theorem fillDot (a b : Color) : dot (fill a) (fill b)=dot a b := by
  simp only [dot,same,fill,missing,mass]
  grind

private theorem component (x y z : Rat)
    (hx : 0≤x) (hy : 0≤y) (hz : 0≤z) (dx : x≤1) (dy : y≤1) (dz : z≤1) :
    x*z+y*z ≤ z+x*y := by
  have h:=Rat.mul_nonneg hz (Rat.mul_nonneg (show 0≤1-x by grind) (show 0≤1-y by grind))
  have g:=Rat.mul_nonneg (show 0≤1-z by grind) (Rat.mul_nonneg hx hy)
  grind

private theorem unit (a : Color) : a.x≤1 ∧ a.y≤1 ∧ a.z≤1 := by
  have t:=a.full
  have x:=a.hx
  have y:=a.hy
  have z:=a.hz
  grind

theorem triangle (a b c : Color) :
    0≤1+dot a b-dot a c-dot b c := by
  have h : ∀ A B C : Color, mass A=1 → mass B=1 → mass C=1 →
      0≤1+dot A B-dot A C-dot B C := by
    intro A B C ta tb tc
    rcases unit A with ⟨ax,ay,az⟩
    rcases unit B with ⟨bx,byy,bz⟩
    rcases unit C with ⟨cx,cy,cz⟩
    have x:=component _ _ _ A.hx B.hx C.hx ax bx cx
    have y:=component _ _ _ A.hy B.hy C.hy ay byy cy
    have z:=component _ _ _ A.hz B.hz C.hz az bz cz
    simp only [dot,ta,tb,tc,same]
    unfold mass at tc
    grind
  have e:=h (fill a) (fill b) (fill c) (fillMass a) (fillMass b) (fillMass c)
  simpa only [fillDot] using e

-- The right-hand side is the actual pair payment after normalization.
theorem priced (a b : Color) (h r : Rat) (hp : 0≤h) (hr : 3*h≤r) :
    h*(1-missing a-missing b+2*dot a b)≤r*same a b := by
  have g:=Rat.mul_nonneg hp (Rat.mul_nonneg (vacancy a).1 (vacancy b).1)
  have t:=Rat.mul_nonneg (show 0≤r-3*h by grind) (nonnegative a b)
  unfold dot missing at *
  grind

theorem clipped (d c u : Rat) (hu : u≤d) :
    u-min u c≤max 0 (d-c) ∧ c-min u c-max 0 (c-d)≤d-u := by
  grind

structure Slot where
  incident : Rat
  diagonal : Rat
  reserve : Rat
  cap : Rat
  t : Rat
  ht : 0≤t
  upper : t≤1

def loss (v : Slot) := (v.incident-v.diagonal-v.reserve*v.cap)*v.t
def unfilled (v : Slot) := v.cap*v.t
def fee (l : Rat) (v : Slot) :=
  max 0 (v.incident-v.diagonal-v.reserve*v.cap-l*v.cap)

theorem oneFee (l : Rat) (v : Slot) :
    loss v≤l*unfilled v+fee l v := by
  have h0 : 0≤fee l v := by unfold fee; grind
  have h1 : v.incident-v.diagonal-v.reserve*v.cap-l*v.cap≤fee l v := by
    unfold fee
    grind
  have x:=Rat.mul_nonneg h0 (show 0≤1-v.t from by have t:=v.upper; grind)
  have y:=Rat.mul_nonneg v.ht
    (show 0≤fee l v-(v.incident-v.diagonal-v.reserve*v.cap-l*v.cap) by grind)
  unfold loss unfilled
  grind

theorem allFees (l : Rat) (vs : List Slot) :
    (vs.map loss).sum ≤ l*(vs.map unfilled).sum + (vs.map (fee l)).sum := by
  induction vs with
  | nil => simp only [List.map_nil, List.sum_nil]; grind
  | cons v vs ih =>
    have p:=oneFee l v
    simp only [List.map_cons,List.sum_cons]
    rw [Rat.mul_add]
    grind

-- H is the edge constant. J is the total of the diagonal, balance,
-- local cut and anchor overrun fees. The premise is the matrix bound
-- before eliminating the unobserved vacancy fractions.
theorem ledger (l V H J price : Rat) (vs : List Slot) (hl : 0≤l)
    (hv : (vs.map unfilled).sum≤V) (hp : H-J-(vs.map loss).sum≤price) :
    H-J-l*V-(vs.map (fee l)).sum≤price := by
  have a:=allFees l vs
  have h:=Rat.mul_nonneg hl (show 0≤V-(vs.map unfilled).sum by grind)
  grind

#print axioms diagonal
#print axioms pair
#print axioms fillDot
#print axioms triangle
#print axioms priced
#print axioms clipped
#print axioms allFees
#print axioms ledger
end C90.Palette
