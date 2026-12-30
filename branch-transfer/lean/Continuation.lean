import Std

/-!
The price of extending a joint recursion. This checks local real-arithmetic
identities on rationals, which suffice for the finite comparisons. See
CONTINUATION.md. The infinite tail estimate is external to this file.
-/
namespace C90.Continuation

private theorem max_eq_left {x y : Rat} (h : y ≤ x) : max x y = x := by grind
private theorem max_eq_right {x y : Rat} (h : x ≤ y) : max x y = y := by grind
private theorem max_self (x : Rat) : max x x = x := by grind

def pp (x : Rat) := max 0 x
def phi (c a r B : Rat) := 1+c*(a+B-1)+(c-r)*pp (1-a-B)
def kernel (c m D : Rat) := m+c*D

-- The low slope r is kappa_c(a). In the saturated region it is c.
theorem twoLines (c a r B : Rat) (hr : r ≤ c)
    (h : (r=c ∧ 0≤1+c*(a-1)) ∨ (r*(1-a)=1 ∧ 1+c*(a-1)≤0)) :
    phi c a r B = max (pp (1+c*(a-1))+r*B) (1+c*(a+B-1)) := by
  unfold phi pp
  rcases h with ⟨h,f⟩ | ⟨h,t⟩
  · subst r
    · rw [max_eq_right f]
      have z : 1+c*(a-1)+c*B=1+c*(a+B-1) := by grind only
      rw [z,max_self]
      grind only
  · rw [max_eq_left t]
    by_cases e : 0 ≤ 1-a-B
    · rw [max_eq_right e]
      have z := Rat.mul_nonneg (show 0≤c-r by grind) e
      grind
    · rw [max_eq_left (show 1-a-B ≤ 0 by grind)]
      have z := Rat.mul_nonneg (show 0≤c-r by grind) (show 0≤-(1-a-B) by grind)
      grind

theorem delta (c a r B D m : Rat) (hd : 0≤D) (hr : r≤c) :
    m+phi c a r (B+D)-phi c a r B =
    max (kernel r m D) (kernel c m D - (c-r)*pp (1-a-B)) := by
  unfold phi pp kernel
  by_cases h : 1-a-B ≤ 0
  · rw [max_eq_left h, max_eq_left (show 1-a-(B+D)≤0 by grind)]
    have z:=Rat.mul_nonneg (show 0≤c-r by grind) hd
    grind
  · have h0 : 0≤1-a-B := by grind
    rw [max_eq_right h0]
    by_cases e : 0 ≤ 1-a-(B+D)
    · rw [max_eq_right e]
      have z:=Rat.mul_nonneg (show 0≤c-r by grind) e
      grind
    · have h1 : 1-a-(B+D)≤0 := by grind
      rw [max_eq_left h1]
      have z:=Rat.mul_nonneg (show 0≤c-r by grind) (show 0≤D-(1-a-B) by grind)
      grind

theorem kernelMonotone (p r s a b D E : Rat)
    (ha : a≤b) (hb : a+p*D≤b+p*E) (he : 0≤E)
    (hp : 0<p) (hr : 0≤r) (hrs : r≤s) (hs : s≤p) :
    kernel r a D ≤ kernel s b E := by
  have h1:=Rat.mul_nonneg (show 0≤p-r by grind) (show 0≤b-a by grind)
  have h2:=Rat.mul_nonneg hr (show 0≤b+p*E-(a+p*D) by grind)
  have h3:=Rat.mul_nonneg (show 0≤s-r by grind) he
  have h4 : 0≤p*(b+r*E-(a+r*D)) := by grind only
  unfold kernel
  by_cases x : 0≤b+r*E-(a+r*D)
  · grind
  · have z:=Rat.mul_pos hp (show 0< -(b+r*E-(a+r*D)) by grind)
    grind

theorem growing (c p r s a b D E X Y U V : Rat)
    (ha : a≤b) (hb : a+p*D≤b+p*E) (hd : 0≤D) (he : 0≤E)
    (hp : 0<p) (hr : 0≤r) (hrs : r≤s) (hsc : s≤c) (hc : c≤p)
    (hx : X≤Y) (hu : U≤V) :
    a+phi c X r (U+D)-phi c X r U ≤ b+phi c Y s (V+E)-phi c Y s V := by
  rw [delta _ _ _ _ _ _ hd (show r≤c by grind),delta _ _ _ _ _ _ he hsc]
  have aa := kernelMonotone p r s a b D E ha hb he hp hr hrs (show s≤p by grind)
  have bb := kernelMonotone p c c a b D E ha hb he hp (by grind) (by grind) hc
  have h1 : pp (1-Y-V) ≤ pp (1-X-U) := by unfold pp; grind
  have h2 : 0≤pp (1-Y-V) := by unfold pp; grind
  have u1:=Rat.mul_nonneg (show 0≤c-r by grind) (show 0≤pp (1-X-U)-pp (1-Y-V) by grind)
  have u2:=Rat.mul_nonneg (show 0≤s-r by grind) h2
  have u3 : (c-s)*pp (1-Y-V) ≤ (c-r)*pp (1-X-U) := by grind only
  grind

theorem low (c a r B D m : Rat) (hd : 0≤D) (hr : r≤c)
    (h : a+B+D≤1) :
    m+phi c a r (B+D)-phi c a r B = kernel r m D := by
  rw [delta _ _ _ _ _ _ hd hr]
  unfold kernel pp
  rw [max_eq_right (show 0≤1-a-B by grind)]
  have z:=Rat.mul_nonneg (show 0≤c-r by grind) (show 0≤1-a-B-D by grind)
  grind

theorem firstHit (g N x y c d p : Rat)
    (hx : x≤c) (hy : y≤d) (hp : 0≤p) (hu : p≤1) :
    N*g + x + p*(y-x) ≤ N*g + c + p*pp (d-c) := by
  have a:=Rat.mul_nonneg (show 0≤1-p by grind) (show 0≤c-x by grind)
  have b:=Rat.mul_nonneg hp (show 0≤d-y by grind)
  have f:=Rat.mul_nonneg hp (show 0≤pp (d-c)-(d-c) by unfold pp; grind)
  grind only

#print axioms twoLines
#print axioms delta
#print axioms kernelMonotone
#print axioms growing
#print axioms low
#print axioms firstHit
end C90.Continuation
