import Std

/-!
The three-color alternative of TRIADIC.md. All denominators are cleared.
This checks the two product bounds and the coefficients of the additive
lower price. The subset transform is checked by direct finite examples.
-/
namespace C90.Cubes

private theorem square (a : Rat) : 0≤a*a := by
  by_cases h : 0≤a
  · exact Rat.mul_nonneg h h
  · have e:=Rat.mul_nonneg (show 0≤-a by grind) (show 0≤-a by grind)
    grind

theorem two (x y : Rat) : 4*x*y≤(x+y)*(x+y) := by
  have h:=square (x-y)
  grind

theorem three (x y z : Rat) (hx : 0≤x) (hy : 0≤y) (hz : 0≤z) :
    27*x*y*z≤(x+y+z)*(x+y+z)*(x+y+z) := by
  have a:=Rat.mul_nonneg hx (square (y-z))
  have b:=Rat.mul_nonneg hy (square (x-z))
  have c:=Rat.mul_nonneg hz (square (x-y))
  have s : 0≤x+y+z := by grind
  have u:=Rat.mul_nonneg s (square (y-z))
  have v:=Rat.mul_nonneg s (square (x-z))
  have w:=Rat.mul_nonneg s (square (x-y))
  grind

-- Use the other two masses when the smallest mass is the bottleneck.
theorem one (x y z H : Rat) (hx : 0≤x) (h : y*z≤H) :
    x*y*z≤x*H := by
  have a:=Rat.mul_nonneg hx (show 0≤H-y*z by grind)
  grind

theorem minimum (x y z H r : Rat) (hx : 0≤x) (hy : 0≤y) (hz : 0≤z)
    (ha : y*z≤H) (hb : x*z≤H) (hc : x*y≤H) (hd : x*y*z≤r*H) :
    x*y*z≤min r (min x (min y z))*H := by
  have a:=one x y z H hx ha
  have b:=one y x z H hy hb
  have c:=one z x y H hz hc
  have h : min r (min x (min y z))=r ∨ min r (min x (min y z))=x ∨
      min r (min x (min y z))=y ∨ min r (min x (min y z))=z := by grind
  rcases h with e|e|e|e <;> rw [e] <;> grind

theorem replacement (a q r h v : Rat)
    (ha : 0≤a) (hq : a≤q) (hr : v≤r) (hh : v≤h) :
    q*v≤a*h+r*(q-a) := by
  have x:=Rat.mul_nonneg ha (show 0≤h-v by grind)
  have y:=Rat.mul_nonneg (show 0≤q-a by grind) (show 0≤r-v by grind)
  grind

theorem product (x y z L m : Rat)
    (hl : 0≤L) (hx : 0≤x) (hy : 0≤y) (ax : x≤L) (ay : y≤L) (az : z≤L)
    (h : 2*L+m≤x+y+z) :
    m*L*L≤x*y*z := by
  have a:=Rat.mul_nonneg (show 0≤L-x by grind) hl
  have b:=Rat.mul_nonneg hx (show 0≤L-y by grind)
  have e:=Rat.mul_nonneg hy (show 0≤L-x by grind)
  have g:=Rat.mul_nonneg (show 0≤L-y by grind) hl
  have uv : x*y≤L*L := by grind
  have p:=Rat.mul_nonneg (show 0≤L-z by grind) (show 0≤L*L-x*y by grind)
  have t:=Rat.mul_nonneg (show 0≤L-y by grind) a
  have s:=Rat.mul_nonneg (show 0≤x+y+z-2*L-m by grind) (square L)
  grind

theorem additive (x y z L m a b c p q : Rat)
    (hl : 0≤L) (hm : 0≤m) (hx : x≤L) (hy : y≤L) (hz : z≤L)
    (h : 2*L+m≤x+y+z) (pa : p≤a) (pb : p≤b) (pc : p≤c)
    (hp : 0≤p) (hq : q≤a+b+c) :
    m*L*q+L*(L-m)*p ≤ a*y*z+b*x*z+c*x*y := by
  have u:=Rat.mul_nonneg (show 0≤L-x by grind) (show 0≤L-y by grind)
  have v:=Rat.mul_nonneg (show 0≤L-x by grind) (show 0≤L-z by grind)
  have w:=Rat.mul_nonneg (show 0≤L-y by grind) (show 0≤L-z by grind)
  have e:=Rat.mul_nonneg hl (show 0≤x+y+z-2*L-m by grind)
  have f:=Rat.mul_nonneg hl (show 0≤L-x by grind)
  have g:=Rat.mul_nonneg hl (show 0≤L-y by grind)
  have j:=Rat.mul_nonneg hl (show 0≤L-z by grind)
  have r:=Rat.mul_nonneg (show 0≤y*z-m*L by grind) (show 0≤a-p by grind)
  have s:=Rat.mul_nonneg (show 0≤x*z-m*L by grind) (show 0≤b-p by grind)
  have t:=Rat.mul_nonneg (show 0≤x*y-m*L by grind) (show 0≤c-p by grind)
  have l:=Rat.mul_nonneg hp (show 0≤x*y+y*z+x*z-L*L-2*m*L by grind)
  have k:=Rat.mul_nonneg (Rat.mul_nonneg hm hl) (show 0≤a+b+c-q by grind)
  grind

#print axioms two
#print axioms three
#print axioms minimum
#print axioms replacement
#print axioms product
#print axioms additive
end C90.Cubes
