import Std

/-!
Four local ingredients of PARTNERS.md. The weights in the finite search
are integers after clearing denominators. These statements concern the
flow and the price accounting, not the distortion estimate.
-/

namespace C90.Partners

-- A shortest active prefix is selected. If the side contains a full
-- prefix it takes the entire mass and the deeper probability u is zero.
theorem priority (s p u deep : Rat)
    (hp : 0 ≤ p) (hu : s*u ≤ 1)
    (full : (u=0 ∧ deep=0) ∨ deep=1) :
    s*(p*u) ≤ p*deep := by
  rcases full with ⟨h,d⟩|d
  · subst u
    subst deep
    grind
  · have z := Rat.mul_nonneg hp (show 0≤1-s*u by grind)
    grind

-- Pay each compatible, deeper partner on the proportion that can see
-- its additional prescribed digits. Sum the individual shares first.
structure Part where
  beta : Rat
  positive : 0≤beta
  times : Rat
  pairMass : Rat

def weight (l : List Part) : Rat := (l.map Part.beta).sum
def special (l : List Part) : Rat :=
  (l.map (fun h => h.beta*(h.times*h.pairMass))).sum

theorem shares (l : List Part) (deep : Rat)
    (h : ∀ x ∈ l, x.times*x.pairMass≤deep) :
    special l ≤ weight l*deep := by
  induction l with
  | nil => simp [special,weight]
  | cons x xs ih =>
    have a:=h x (by simp)
    have b:=Rat.mul_nonneg x.positive (show 0≤deep-x.times*x.pairMass by grind)
    have c:=ih (by intro y hy; exact h y (by simp [hy]))
    simp only [special,weight,List.map_cons,List.sum_cons] at c ⊢
    rw [Rat.add_mul]
    grind

theorem vertex (l : List Part) (deep shallow price base : Rat)
    (hp : 0≤deep) (cap : base+weight l≤price)
    (h : ∀ x ∈ l, x.times*x.pairMass≤deep) :
    price*shallow+base*deep+special l ≤ price*(shallow+deep) := by
  have a:=shares l deep h
  have b:=Rat.mul_nonneg (show 0≤price-(base+weight l) by grind) hp
  grind

-- The cheapest r positions of any ordered list cost floor(r^2/4).
def cost : Nat → Nat
  | 0 => 0
  | n+1 => cost n+(n+1)/2

theorem formula (n : Nat) : cost n=n*n/4 := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [cost,ih]
    have a : n=2*(n/2) ∨ n=2*(n/2)+1 := by omega
    rcases a with a|a
    · have h : n*n=4*((n/2)*(n/2)) := by
        calc
         _ = (2*(n/2))*(2*(n/2)) := congrArg (fun t => t*t) a
         _ = _ := by grind
      have e : (n+1)*(n+1)=n*n+2*n+1 := by grind
      omega
    · have h : n*n=4*((n/2)*(n/2))+4*(n/2)+1 := by
        calc
         _ = (2*(n/2)+1)*(2*(n/2)+1) := congrArg (fun t => t*t) a
         _ = _ := by grind
      have e : (n+1)*(n+1)=n*n+2*n+1 := by grind
      omega

theorem bipartite (left right : Nat) : left*right ≤ cost (left+right) := by
  rw [formula]
  have h : 4*(left*right)≤(left+right)*(left+right) := by
    by_cases le : left≤right
    · have b : left+(right-left)=right := by omega
      calc
        _ = 4*(left*(left+(right-left))) := by rw [b]
        _ ≤ (left+(left+(right-left)))*(left+(left+(right-left))) := by
          have z:=Nat.zero_le ((right-left)*(right-left))
          grind
        _ = _ := by rw [b]
    · have b : right+(left-right)=left := by omega
      calc
        _ = 4*((right+(left-right))*right) := by rw [b]
        _ ≤ ((right+(left-right))+right)*((right+(left-right))+right) := by
          have z:=Nat.zero_le ((left-right)*(left-right))
          grind
        _ = _ := by rw [b]
  omega

theorem singleCharge (x y a b : Rat) :
    x ≤ a + max 0 (max (x-a) (y-b)) ∧
    y ≤ b + max 0 (max (x-a) (y-b)) := by
  grind

#print axioms priority
#print axioms shares
#print axioms vertex
#print axioms formula
#print axioms bipartite
#print axioms singleCharge

end C90.Partners
