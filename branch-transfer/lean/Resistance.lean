import Std

/-!
Local ingredients of RESISTANCE.md. The complex product is represented by
a rational pair. The arguments already contain the chosen signs and the
division by the radius. The product bound uses a cubic on [0,1].
-/
namespace C90.Resistance

private theorem square (x : Rat) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact Rat.mul_nonneg h h
  · have u : 0 ≤ -x := by grind
    have b := Rat.mul_nonneg u u
    grind only

def energy : List Rat → Rat
  | [] => 0
  | x::xs => x*x + energy xs

def phase : List Rat → Rat × Rat
  | [] => (1,0)
  | x::xs =>
    let z := phase xs
    (z.1-x*z.2,z.2+x*z.1)

def norm (z : Rat × Rat) := z.1*z.1+z.2*z.2
def poly (s : Rat) := 4+4*s+2*s*s+s*s*s

theorem energyPositive (xs : List Rat) : 0 ≤ energy xs := by
  induction xs with
  | nil => simp [energy]
  | cons x xs ih =>
    have ss := square x
    rw [energy]
    grind

theorem phaseNorm (x : Rat) (xs : List Rat) :
    norm (phase (x::xs))=(1+x*x)*norm (phase xs) := by
  simp only [phase,norm]
  grind only

theorem cubic (s t : Rat) (hs : 0≤s) (ht : 0≤t) (he : s≤1) :
    (1+t)*poly s ≤ poly (s+t) := by
  have a := Rat.mul_nonneg (square s) (show 0≤1-s by grind)
  have b := Rat.mul_nonneg (show 0≤2+3*s by grind) ht
  have c := square t
  have d := Rat.mul_nonneg ht (show 0≤s*s*(1-s)+(2+3*s)*t+t*t by grind)
  unfold poly
  grind only

theorem phaseBound (xs : List Rat) (h : energy xs ≤ 1) :
    4*norm (phase xs) ≤ poly (energy xs) := by
  induction xs with
  | nil =>
    simp [energy,norm,phase,poly]
    grind
  | cons x xs ih =>
    have a := energyPositive xs
    have b := square x
    rw [energy] at h ⊢
    have t : energy xs ≤ 1 := by grind
    have d := cubic _ _ a b t
    have g := ih t
    have e := Rat.mul_nonneg (show 0 ≤ 1+x*x by grind)
      (show 0≤poly (energy xs)-4*norm (phase xs) by grind)
    rw [phaseNorm, Rat.add_comm (x*x)]
    grind only

theorem imaginaryBound (xs : List Rat) (h : energy xs ≤ 1) :
    -10 ≤ 6*(phase xs).2 ∧ 6*(phase xs).2 ≤ 10 := by
  have a := energyPositive xs
  have b := Rat.mul_nonneg a (show 0≤1-energy xs by grind)
  have c := Rat.mul_nonneg (square (energy xs)) (show 0≤1-energy xs by grind)
  have d := phaseBound xs h
  have e := square (phase xs).1
  have u : 36*(phase xs).2*(phase xs).2 ≤ 99 := by
    unfold poly norm at d
    grind only
  constructor
  · by_cases j : -10 ≤ 6*(phase xs).2
    · exact j
    have g := Rat.mul_pos (show 0 < -6*(phase xs).2-10 by grind)
        (show 0 < -6*(phase xs).2+10 by grind)
    grind only
  · by_cases j : 6*(phase xs).2 ≤ 10
    · exact j
    have g := Rat.mul_pos (show 0 < 6*(phase xs).2-10 by grind)
        (show 0 < 6*(phase xs).2+10 by grind)
    grind only

-- Conditional averaging of r times the real part plus s times the
-- imaginary part after attaching the independent signed factors.
def average : List Rat → Rat → Rat → Rat
  | [], r, _ => r
  | x::xs, r, s => (average xs (r+x*s) (s-x*r)+average xs (r-x*s) (s+x*r))/2

theorem mean (xs : List Rat) (r s : Rat) : average xs r s = r := by
  induction xs generalizing r s with
  | nil => rfl
  | cons x xs ih =>
    rw [average,ih,ih]
    grind

-- At the distinguished sign the average becomes a signed difference.
def coefficient (x : Rat) (tail : List Rat) : List Rat → Rat → Rat → Rat
  | [], r, s => (average tail (r+x*s) (s-x*r)-average tail (r-x*s) (s+x*r))/2
  | y::ys, r, s =>
    (coefficient x tail ys (r+y*s) (s-y*r)+coefficient x tail ys (r-y*s) (s+y*r))/2

theorem linear (x : Rat) (tail front : List Rat) (r s : Rat) :
    coefficient x tail front r s = x*s := by
  induction front generalizing r s with
  | nil =>
    rw [coefficient,mean,mean]
    grind
  | cons y ys ih =>
    rw [coefficient,ih,ih]
    grind

theorem potential (form x y change G : Rat)
    (hp : 0≤form+2*change*((x-y)/2)*((y-x)/2)) (hc : G≤2*change) :
    G*((x-y)*(x-y))≤4*form := by
  have h := Rat.mul_nonneg (show 0≤2*change-G by grind) (square (x-y))
  grind

theorem totals (s g : Rat) (hs : s≤688/687) (hg : g≤2) :
    376*s+g*28*14/11 < 448 ∧
    (75*s+16/3)/2+38*4*s+2*11*8/3 < 2188/7 ∧
    (3/2)*(56*s+16)+64*s < 1556/7 := by
  grind

#print axioms phaseNorm
#print axioms cubic
#print axioms phaseBound
#print axioms imaginaryBound
#print axioms mean
#print axioms linear
#print axioms potential
#print axioms totals
end C90.Resistance
