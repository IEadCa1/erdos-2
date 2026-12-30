import Std

/-!
A lower bound and rigidity for the mod-four single-deletion test in SHARP.md.
We start with the integer moment identities of one rational realization,
cleared by a common multiplier M. No bound is placed on M.
-/
namespace C90.Sharp

-- k ordinary leaves. P and Z are the two scaled odd probabilities.
-- R is the scaled probability of both being odd before the deletion.
def rem (k P Z R g : Int) : Int := P + Z - 2*R - (2*k - 4)*g

theorem rigidity (k Q P Z R a b d g : Int)
    (hk : 18 ≤ k) (hQ : Q ≤ 5*k) (hQ2 : Q % 2 = 0) (hP : P % 2 = 0) (hZ : Z % 2 = 0)
    (hd : d = P + (k-1)*a) (hb : b = -d-g)
    (h0 : 0 ≤ d) (h1 : 1 ≤ g) (hmod : (3*R + b) % 4 = 0)
    (hR : (2*k - 1)*g + d ≤ R)
    (hu : P + Z ≤ Q + R - k*g)
    (hs : 0 ≤ rem k P Z R g)
    (hl : 10*(P-Z) ≤ 25*rem k P Z R g + Q)
    (hr : 10*(Z-P) ≤ 25*rem k P Z R g + Q)
    (he : rem k P Z R g = 0 → P = Z) :
    5*k - 1 ≤ Q ∧ g = 1 ∧ 0 ≤ d ∧ d ≤ 1 ∧ Q = 5*k - 1 + d ∧
    a = -3 ∧ P = 3*k - 3 + d ∧ Z = 3*k + 3 + d ∧ R = 2*k + 1 + d := by
  unfold rem at *
  have hg : g = 1 := by
    by_cases h : g=1
    · exact h
    exfalso
    have e := Int.mul_nonneg (show 0 ≤ 5*k-5 by omega) (show 0 ≤ g-2 by omega)
    grind
  subst g
  have ha : a = -3 := by
    by_cases bad : a = -3
    · exact bad
    exfalso
    rcases (show a ≤ -4 ∨ -2 ≤ a by omega) with u | u
    · have e := Int.mul_nonneg (show 0 ≤ k-1 by omega) (show 0 ≤ -4-a by omega)
      have v : d ≤ P-4*(k-1) := by grind
      omega
    · have e := Int.mul_nonneg (show 0 ≤ k-1 by omega) (show 0 ≤ 2+a by omega)
      have v : P-2*(k-1) ≤ d := by grind
      omega
  subst a
  by_cases eq : P+Z-2*R-(2*k-4)*1=0
  · have := he eq
    omega
  · omega


theorem square (x : Int) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)

theorem signBound (a z : Int) (hz : -1 ≤ z) (hw : z ≤ 1) : 0 ≤ a*(a+z) := by
  by_cases h : 0 < a
  · exact Int.mul_nonneg (by omega) (by omega)
  by_cases h' : a = 0
  · simp [h']
  exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)

theorem marked (a x z : Int) (hx : -1 ≤ x) (hy : x ≤ 1)
    (hz : -1 ≤ z) (hw : z ≤ 1) :
    2*a*x ≤ x*x*(z*z)-x*z + 2*a*(a+z) := by
  have h1 := signBound a (-1) (by omega) (by omega)
  have h2 := signBound a 1 (by omega) (by omega)
  have h3 := square a
  have h4 := square (a+1)
  have h5 := square (a-1)
  rcases (show x = -1 ∨ x = 0 ∨ x = 1 by omega) with r | r | r <;>
    rcases (show z = -1 ∨ z = 0 ∨ z = 1 by omega) with v | v | v <;>
    subst x <;> subst z <;> grind

-- Data for a deterministic assignment. s,t are the signs at i and z.
-- The three nonnegative remainders are the terms W in (1), grouped as
-- ordinary, special and marked-neighbor sums. w is the single W_zi.
structure Atom where
  mass : Int
  pos : 0 ≤ mass
  s : Int
  t : Int
  ls : -1 ≤ s
  us : s ≤ 1
  lt : -1 ≤ t
  ut : t ≤ 1
  K : Int
  H : Int
  ord : Int
  sp : Int
  w : Int
  adj : Int
  bord : 0 ≤ ord
  bsp : 0 ≤ w
  bin : w ≤ sp
  badj : adj ≤ ord

def X (a : Atom) := a.s*a.s
def Y (a : Atom) := a.t*a.t
def both (a : Atom) := X a * Y a
def pairPrice (a : Atom) := a.s*a.t+a.w
def charge (a : Atom) := a.H*(a.H+a.t)+2*a.ord+a.sp
def ordinary (a : Atom) := a.H*a.H+2*a.ord
def incident (a : Atom) := a.H*a.s+a.adj

theorem unit (a : Atom) : (X a=0 ∨ X a=1) ∧ (Y a=0 ∨ Y a=1) := by
  have l:=a.ls
  have r:=a.us
  have u:=a.lt
  have v:=a.ut
  unfold X Y
  rcases (show a.s = -1 ∨ a.s = 0 ∨ a.s = 1 by omega) with h | h | h <;>
    rcases (show a.t = -1 ∨ a.t = 0 ∨ a.t = 1 by omega) with g | g | g <;>
    simp [h,g]

theorem localPrice (a : Atom) :
    2*incident a ≤ both a - pairPrice a + 2*charge a := by
  have m := marked a.H a.s a.t a.ls a.us a.lt a.ut
  have o := a.bord
  have t := a.bsp
  have i := a.bin
  have j := a.badj
  unfold incident both X Y pairPrice charge
  grind

def avg (f : Atom → Int) (xs : List Atom) : Int :=
  (xs.map fun a => a.mass*f a).sum

def ones (_ : Atom) : Int := 1

theorem totals (xs : List Atom) :
    0 ≤ avg ordinary xs ∧ 0 ≤ avg charge xs ∧
    2 * avg incident xs ≤ avg both xs - avg pairPrice xs + 2 * avg charge xs ∧
    avg X xs + avg Y xs ≤ avg ones xs + avg both xs := by
  induction xs with
  | nil => simp [avg]
  | cons a xs ih =>
    have ha : 0 ≤ ordinary a := by
      have s := square a.H
      have t := a.bord
      unfold ordinary
      omega
    have hb : 0 ≤ charge a := by
      have s := signBound a.H a.t a.lt a.ut
      have t := a.bord
      have g := a.bsp
      have f := a.bin
      unfold charge
      omega
    have hc := Int.sub_nonneg_of_le (localPrice a)
    have hd : 0 ≤ ones a + both a - (X a + Y a) := by
      rcases unit a with ⟨s|s,t|t⟩ <;> simp [ones,both,s,t]
    have h1:=Int.mul_nonneg a.pos ha
    have h2:=Int.mul_nonneg a.pos hb
    have h3:=Int.mul_nonneg a.pos hc
    have h4:=Int.mul_nonneg a.pos hd
    simp only [avg,List.map_cons,List.sum_cons] at ih ⊢
    grind

def T (k : Int) (a : Atom) := 2*a.K-k*(X a+Y a)
def xx (a : Atom) := a.K*X a
def yy (a : Atom) := a.K*Y a
def sq (a : Atom) := a.K*a.K
def T2 (k : Int) (a : Atom) := T k a * T k a

theorem expand (k : Int) (xs : List Atom) :
    avg (T k) xs = 2*avg Atom.K xs-k*(avg X xs+avg Y xs) ∧
    avg (T2 k) xs = 4*avg sq xs-4*k*(avg xx xs+avg yy xs)
        +k*k*(avg X xs+avg Y xs+2*avg both xs) := by
  induction xs with
  | nil => simp [avg]
  | cons a xs ih =>
    have h : (X a + Y a)*(X a+Y a) = X a+Y a+2*both a := by
      rcases unit a with ⟨s|s,t|t⟩ <;> simp [both,s,t]
    have hh : T2 k a = 4*sq a-4*k*(xx a+yy a)+k*k*(X a+Y a+2*both a) := by
      have h1 := congrArg (fun z => k*k*z) h
      unfold T2 T sq xx yy
      grind
    have ht : T k a=2*a.K-k*(X a+Y a) := rfl
    simp only [avg,List.map_cons,List.sum_cons] at ih ⊢
    rw [ih.1, ih.2, ht, hh]
    constructor <;> grind only

theorem tangent (k c : Int) (xs : List Atom) :
    2*k*c*avg (T k) xs ≤ c*c*avg (T2 k) xs + k*k*avg ones xs := by
  induction xs with
  | nil => simp [avg]
  | cons a xs ih =>
    have e:=Int.mul_nonneg a.pos (square (c*T k a-k))
    have h : T2 k a=T k a*T k a := rfl
    have u : ones a=1 := rfl
    simp only [avg,List.map_cons,List.sum_cons] at ih ⊢
    have eq : c*c*(a.mass*T2 k a)+k*k*(a.mass*ones a)-2*k*c*(a.mass*T k a)
                = a.mass*((c*T k a-k)*(c*T k a-k)) := by
      rw [u,h]
      grind only
    rw [Int.mul_add, Int.mul_add, Int.mul_add]
    omega


-- Q is twice the denominator. Multiplying all repaired masses by M
-- clears any additional denominators. r is the changed mass in these units.
structure Repair (xs : List Atom) (k Q P Z R b d g M r : Int) : Prop where
  pos : 0 < M
  norm : avg ones xs=M*Q
  x : avg X xs=M*P
  y : avg Y xs=M*Z
  joint : avg both xs=M*R-r
  prod : avg pairPrice xs=M*b+r
  markedMean : avg incident xs=M*d
  ordinaryMean : avg ordinary xs=M*k*d
  paid : avg charge xs=r-M*k*g
  count : avg Atom.K xs=M*k*P
  second : avg sq xs=k*avg xx xs
  rooted : avg yy xs=M*k*R-r

variable {xs : List Atom} {k Q P Z R b d g M r : Int}

theorem repairPrices (u : Repair xs k Q P Z R b d g M r)
    (hk : 18 ≤ k) (hb : b = -d-g) :
    0 ≤ d ∧ (2*k - 1)*g+d ≤ R ∧ P+Z ≤ Q+R-k*g ∧ M*k*g ≤ r := by
  obtain ⟨ho,hc,hp,hj⟩:=totals xs
  rw [u.ordinaryMean] at ho
  rw [u.paid] at hc
  rw [u.markedMean,u.joint,u.prod,u.paid,hb] at hp
  rw [u.x,u.y,u.norm,u.joint] at hj
  refine ⟨Int.nonneg_of_mul_nonneg_right ho (Int.mul_pos u.pos (by omega)), ?_, ?_, by omega⟩
  · apply Int.le_of_mul_le_mul_left _ u.pos
    grind only
  · apply Int.le_of_mul_le_mul_left _ u.pos
    grind only

theorem momentBound (u : Repair xs k Q P Z R b d g M r)
    (hk : 18 ≤ k) (hu : M*k*g ≤ r) :
    avg (T k) xs = M*k*(P-Z) ∧
    avg (T2 k) xs ≤ M*k*k*rem k P Z R g := by
  obtain ⟨a,c⟩:=expand k xs
  rw [u.count,u.x,u.y] at a
  rw [u.second,u.rooted,u.x,u.y,u.joint] at c
  have h := Int.mul_nonneg
    (Int.mul_nonneg (show 0 ≤ k by omega) (show 0 ≤ 2*k-4 by omega))
    (Int.sub_nonneg_of_le hu)
  unfold rem
  constructor
  · rw [a]
    grind only
  · rw [c]
    grind only

theorem necessary (u : Repair xs k Q P Z R b d g M r)
    (hk : 18 ≤ k) (hu : M*k*g ≤ r) :
    0 ≤ rem k P Z R g ∧
    ∀ c : Int, 2*c*(P-Z) ≤ c*c*rem k P Z R g + Q := by
  obtain ⟨ha,hb⟩:=momentBound u hk hu
  have hpos:=Int.mul_pos (Int.mul_pos u.pos (show 0<k by omega)) (show 0<k by omega)
  constructor
  · have e : 0 ≤ avg (T2 k) xs := by
      clear u ha hb
      induction xs with
      | nil => simp [avg]
      | cons a xs ih =>
        have c : 0 ≤ a.mass*T2 k a := Int.mul_nonneg a.pos (square _)
        simp only [avg,List.map_cons,List.sum_cons] at ih ⊢
        omega
    exact Int.nonneg_of_mul_nonneg_right (Int.le_trans e hb) hpos
  · intro c
    have t:=tangent k c xs
    rw [u.norm,ha] at t
    have z:=Int.mul_nonneg (square c) (Int.sub_nonneg_of_le hb)
    apply Int.le_of_mul_le_mul_left _ hpos
    grind only

theorem sharpLower (u : Repair xs k Q P Z R b d g M r)
    (hk : 18 ≤ k) (hQ2 : Q % 2 = 0) (hP : P % 2 = 0) (hZ : Z % 2 = 0)
    (a : Int) (hd : d = P + (k-1)*a) (hb : b = -d-g)
    (hg : 1 ≤ g) (hmod : (3*R + b) % 4 = 0) :
    5*k-1 ≤ Q ∧ (Q ≤ 5*k → (g=1 ∧ 0 ≤ d ∧ d ≤ 1 ∧ Q=5*k-1+d ∧
        a = -3 ∧ P=3*k-3+d ∧ Z=3*k+3+d ∧ R=2*k+1+d)) := by
  by_cases hq : Q ≤ 5*k
  · obtain ⟨h0,h1,h2,h3⟩:=repairPrices u hk hb
    obtain ⟨s,t⟩:=necessary u hk h3
    have hl := t 5
    have hr := t (-5)
    have he : rem k P Z R g = 0 → P = Z := by
      intro hz
      have plus := t (5*k)
      have minus := t (-5*k)
      rw [hz,Int.mul_zero] at plus minus
      have z : 0 < 5*k := by omega
      apply Int.le_antisymm
      · have a1 : (5*k)*(2*(P-Z)) ≤ (5*k)*1 := by grind only
        have := Int.le_of_mul_le_mul_left a1 z
        omega
      · have a1 : (5*k)*(2*(Z-P)) ≤ (5*k)*1 := by grind only
        have := Int.le_of_mul_le_mul_left a1 z
        omega
    have key:=rigidity k Q P Z R a b d g hk hq hQ2 hP hZ hd hb h0 hg hmod h1 h2 s
      (by omega) (by omega) he
    exact ⟨key.1,fun _ => key.2⟩
  · exact ⟨by omega, fun h => (hq h).elim⟩

#print axioms rigidity
#print axioms localPrice
#print axioms totals
#print axioms expand
#print axioms tangent
#print axioms repairPrices
#print axioms momentBound
#print axioms necessary
#print axioms sharpLower
end C90.Sharp
