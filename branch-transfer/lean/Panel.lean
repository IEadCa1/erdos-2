import Std

/-!
A one-sided rounded Schur update, in rational coordinates. The bound uses
only a nearest multiple for each column entry. This file does not verify
the C++ parser, overflow checks, blocked product or matrix generation.
-/
namespace C90.Panel

private theorem sq (x : Rat) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact Rat.mul_nonneg h h
  · have := Rat.mul_nonneg (show 0 ≤ -x by grind) (show 0 ≤ -x by grind)
    grind

def count : List (Rat × Rat) → Rat
  | [] => 0
  | _ :: l => 1 + count l

def err : List (Rat × Rat) → Rat
  | [] => 0
  | (e,x) :: l => e*x + err l

def mass : List (Rat × Rat) → Rat
  | [] => 0
  | (_,x) :: l => x*x + mass l

private theorem step (a b k u v : Rat)
    (hk : 0 < k) (ha : a*a ≤ u) (hb : b*b ≤ k*v) :
    (a+b)*(a+b) ≤ (k+1)*(u+v) := by
  have p := Rat.mul_nonneg (show 0 ≤ k*(k+1) by
    have := sq k
    grind) (show 0 ≤ u-a*a by grind)
  have q := Rat.mul_nonneg (show 0 ≤ k+1 by grind) (show 0 ≤ k*v-b*b by grind)
  have r := sq (k*a-b)
  apply Classical.byContradiction
  intro h
  have := Rat.mul_pos hk (show 0 < (a+b)*(a+b) - (k+1)*(u+v) by grind)
  grind

theorem errorSum (l : List (Rat × Rat)) (p : Rat)
    (h : ∀ z ∈ l, -p ≤ 2*z.1 ∧ 2*z.1 ≤ p) :
    0 ≤ count l ∧ 0 ≤ mass l ∧ 4*err l*err l ≤ count l*p*p*mass l := by
  induction l with
  | nil => simp [count, mass, err]
  | cons z l ih =>
    obtain ⟨e,x⟩ := z
    simp only [List.forall_mem_cons] at h
    have b := ih h.2
    have c := sq x
    have a := Rat.mul_nonneg
      (Rat.mul_nonneg (show 0 ≤ p-2*e by grind) (show 0 ≤ p+2*e by grind)) c
    simp only [count, mass, err]
    refine ⟨by grind, by grind, ?_⟩
    by_cases hk : 0 < count l
    · have := step (2*e*x) (2*err l) (count l) (p*p*x*x) (p*p*mass l)
        hk (by grind) (by grind)
      grind
    · have hm := Rat.mul_nonneg (sq p) b.2.1
      have hr := sq (err l)
      have he : err l = 0 := by
        have hc : count l = 0 := by grind
        have hq : 4*err l*err l ≤ count l*p*p*mass l := b.2.2
        rw [hc] at hq
        by_cases h1 : 0 < err l
        · have := Rat.mul_pos h1 h1
          grind
        · by_cases h2 : err l < 0
          · have := Rat.mul_pos (show 0 < -err l by grind) (show 0 < -err l by grind)
            grind
          · grind
      have hc : count l = 0 := by grind
      rw [he,hc]
      grind

-- After multiplying by 4R, the missing square is 4(pz-Re)^2.
theorem schur (p d e z m R : Rat)
    (hm : 0 ≤ m) (hR : 0 < R) (he : 4*e*e ≤ p*p*m)
    (hd : (R+1)*p*p ≤ R*d) :
    (p*z+e)*(p*z+e) ≤ d*(z*z+R*m/4) := by
  have a := Rat.mul_nonneg (show 0 ≤ R*d-(R+1)*p*p by grind) (sq z)
  have b := Rat.mul_nonneg (show 0 ≤ R*d-(R+1)*p*p by grind) (Rat.mul_nonneg (show 0 ≤ R by grind) hm)
  have c := Rat.mul_nonneg (show 0 ≤ R*(R+1) by
    have := sq R
    grind) (show 0 ≤ p*p*m-4*e*e by grind)
  have f := sq (p*z-R*e)
  apply Classical.byContradiction
  intro h
  have := Rat.mul_pos hR (show 0 < (p*z+e)*(p*z+e)-d*(z*z+R*m/4) by grind)
  grind

theorem panel (l : List (Rat × Rat)) (p d z R : Rat)
    (h : ∀ v ∈ l, -p ≤ 2*v.1 ∧ 2*v.1 ≤ p)
    (hR : 0 < R) (hd : (R+1)*p*p ≤ R*d) :
    (p*z+err l)*(p*z+err l) ≤ d*(z*z+R*(count l*mass l)/4) := by
  have b := errorSum l p h
  apply schur _ _ _ _ _ _ (Rat.mul_nonneg b.1 b.2.1) hR _ hd
  grind

#print axioms errorSum
#print axioms schur
#print axioms panel
end C90.Panel
