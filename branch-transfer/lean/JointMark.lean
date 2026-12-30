import Std

/-! Local inequalities in BOTH.md. The support transpose, ordering
    on the real axes and the numerical root prices are separate. -/
namespace C90.JointMark

theorem cappedEdge (x y h k a b : Rat)
    (mono : x ≤ y) (cover : b-a ≤ k-h) :
    b-a+min a (h-x)-min b (k-y) ≤ y-x := by
  simp only [Rat.min_def]
  split <;> split <;> grind

theorem limit (u f m l : Rat) (first : f ≤ u) (fixed : f ≤ m)
    (cost : l ≤ m) : f-(m-l) ≤ min u l := by
  rw [Rat.min_def]
  split <;> grind

private theorem leMul (a b c : Rat) (h : a ≤ b) (p : 0 ≤ c) :
    a*c ≤ b*c := by
  have := Rat.mul_nonneg (show 0 ≤ b-a by grind) p
  grind

theorem revenue (d l t a v e g : Rat)
    (hd : 0 ≤ d) (hl : 0 ≤ l) (ht : 0 ≤ t) (ha : 0 ≤ a)
    (hv : 0 ≤ v) (he : 0 ≤ e) (hg : a ≤ g) (hi : a ≤ v+e) :
    min t l * a ≤ t*v + min d l*e + max 0 (l-d)*g := by
  let r := min t (min d l)
  have hr : 0 ≤ r := by simp only [r,Rat.min_def]; split <;> split <;> grind
  have hu : r ≤ t := by simp only [r,Rat.min_def]; split <;> grind
  have hw : r ≤ min d l := by unfold r; rw [Rat.min_def]; split <;> grind
  have hp : 0 ≤ max 0 (l-d) := by rw [Rat.max_def]; split <;> grind
  have amount : min t l ≤ r + max 0 (l-d) := by
    simp only [r,Rat.min_def,Rat.max_def]
    grind
  have h1 := leMul _ _ _ amount ha
  have h2 := leMul _ _ _ hi hr
  have h3 := leMul _ _ _ hu hv
  have h4 := leMul _ _ _ hw he
  have h5 := leMul _ _ _ hg hp
  grind

theorem twoUses (h d u l t : Rat) (hu : u ≤ h-d)
    (ht : u ≤ t) (hl : l ≤ max 0 (h-t)) (hd : 0 ≤ d) :
    u + max 0 (l-d) ≤ h-d := by
  simp only [Rat.max_def] at *
  split at hl <;> split <;> grind

theorem capDifference (f m l : Rat) (h : f ≤ m) (hn : 0 ≤ l) :
    max 0 (f-(m-l)) ≤ l := by
  rw [Rat.max_def]
  split <;> grind

theorem orderStep (p g b d f u v : Rat) (hv : 0 ≤ v)
    (hf : g-b=f-d) (h : g ≤ f) :
    (p-g+b)*u + g*v ≤ p*u - f*(u-v) + d*u := by
  have hv' := leMul _ _ _ h hv
  have eq : (g-b)*u = (f-d)*u := by rw [hf]
  grind

#print axioms cappedEdge
#print axioms limit
#print axioms revenue
#print axioms twoUses
#print axioms capDifference
#print axioms orderStep
end C90.JointMark
