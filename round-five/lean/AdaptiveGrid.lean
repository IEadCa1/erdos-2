import Std

/-! Analytical certificate for the surviving 12 by 7 grid.
The first lemma relates a scaled rational price to its integer table.
The last inequality is uniform over every allowed count vector. -/
namespace ErdosTwo.AdaptiveGrid

def weight : Nat → Rat
  | 0 | 1 => 1
  | 6 => 7 / 6
  | 7 => 1
  | _ => 7 / 5

def reward : Nat → Int
  | 0 => 0
  | 1 => 60
  | 2 => -126
  | 3 => -336
  | 4 => -546
  | 5 => -756
  | 6 => -805
  | _ => -840

theorem table :
    ∀ k : Fin 8,
    (1 : Rat) ≤ weight k ∧ weight k ≤ 7/5 ∧ (k.val : Rat)*weight k ≤ 7 ∧
    (reward k : Rat) =
        if k.val = 0 then 0 else 150 * weight k * (7/5 - k.val) := by
  decide +kernel

def score (xs : List Nat) : Int := (xs.map reward).sum

theorem single (k : Nat) : reward k ≤ 60 := by
  unfold reward
  split <;> omega

theorem line (k : Nat) (h : k ≤ 6) : reward k + 173*(k : Int) ≤ 233 := by
  unfold reward
  split <;> omega

theorem allBound (xs : List Nat) : score xs ≤ 60*(xs.length : Int) := by
  induction xs with
  | nil => simp [score]
  | cons a xs ih =>
    have h := single a
    have t : score (a::xs) = reward a + score xs := by simp [score]
    simp only [List.length_cons]
    omega

theorem withFull (xs : List Nat) (hf : 7 ∈ xs) :
    score xs + 900 ≤ 60*(xs.length : Int) := by
  induction xs with
  | nil => simp at hf
  | cons a xs ih =>
    have t : score (a::xs) = reward a + score xs := by simp [score]
    simp only [List.length_cons]
    rcases List.mem_cons.mp hf with rfl | hs
    · have s := allBound xs
      have : reward 7 = -840 := by decide
      omega
    · have s := single a
      have := ih hs
      omega

theorem allLine (xs : List Nat) (h : ∀ k ∈ xs, k ≤ 6) :
    score xs + 173*(xs.sum : Int) ≤ 233*(xs.length : Int) := by
  induction xs with
  | nil => simp [score]
  | cons a xs ih =>
    have t : score (a::xs) = reward a + score xs := by simp [score]
    have r := line a (h a (by simp))
    have z := ih (fun k hk => h k (by simp [hk]))
    simp only [List.length_cons,List.sum_cons]
    omega

-- 126 is 150 times the single-cell fee (7/5)(3/5).
theorem forbid (xs : List Nat) (h : ∀ k ∈ xs, k ≤ 7)
    (n : xs.length = 12) (t : 17 ≤ xs.sum) : score xs + 126 ≤ -19 := by
  by_cases h7 : 7 ∈ xs
  · have := withFull xs h7
    omega
  · have r : ∀ k ∈ xs, k ≤ 6 := by
      intro k hk
      have a := h k hk
      have b : k ≠ 7 := fun b => h7 (b ▸ hk)
      omega
    have := allLine xs r
    omega

theorem tight :
    score (6 :: List.replicate 11 1) + 126 = -19 ∧
    (1 : Rat) - 19 / (150*84) = 12581/12600 := by
  decide +kernel

theorem common (x y : Rat) (hx : y ≤ x) (hy : 1 ≤ y) :
    1 + ((17/5)*x-3*y)/84 ≥ 211/210 := by
  grind

end ErdosTwo.AdaptiveGrid
