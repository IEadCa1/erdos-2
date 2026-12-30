import Std

/-!
The two recurrences of PATH_PRICES.md on arbitrary finite binary trees.
Weights are nonnegative integers. The separate sorting and equality
constructions on ideals are in the accompanying argument.
-/
namespace C90.PathPrices

inductive Tree where
  | leaf : Nat → Nat → Tree
  | fork : Tree → Tree → Tree

def first : Tree → Nat
  | .leaf a _ => a
  | .fork l r => first l + first r

def second : Tree → Nat
  | .leaf _ b => b
  | .fork l r => second l + second r

def mass (x : Tree) := min (first x) (second x)

def direct : Tree → Nat
  | .leaf a b => min a b
  | .fork l r => direct l + direct r

def price : Tree → Nat
  | .leaf a b => min a b
  | .fork l r => min (price l + mass r) (mass l + price r)

def created (l r : Tree) := mass (.fork l r) - (mass l + mass r)

def chain : Tree → Nat
  | .leaf _ _ => 0
  | .fork l r => created l r + max (chain l) (chain r)

def mixed : Tree → Nat
  | .leaf _ _ => 0
  | .fork l r => mixed l + mixed r + created l r

def residue : Tree → Tree
  | .leaf a b => .leaf (a-b) (b-a)
  | .fork l r => .fork (residue l) (residue r)

theorem accounting (l r : Tree) :
    created l r + mass l + mass r = mass (.fork l r) := by
  simp only [created,mass,first,second]
  omega

theorem tickets (t : Tree) :
    direct t + mixed t = mass t ∧ price t + chain t = mass t ∧
    direct t ≤ price t := by
  induction t with
  | leaf a b => simp [mass,first,second,direct,mixed,price,chain]
  | fork l r il ir =>
    have := accounting l r
    simp only [direct,mixed,price,chain]
    omega

theorem removeDirect (t : Tree) :
    first (residue t) + direct t = first t ∧
    second (residue t) + direct t = second t ∧
    mass (residue t) + direct t = mass t ∧
    price (residue t) + direct t = price t := by
  induction t with
  | leaf a b =>
    simp only [residue,first,second,mass,direct,price]
    omega
  | fork l r il ir =>
    have f : first (residue (.fork l r)) + direct (.fork l r) = first (.fork l r) := by
      simp only [residue,first,direct]
      omega
    have s : second (residue (.fork l r)) + direct (.fork l r) = second (.fork l r) := by
      simp only [residue,second,direct]
      omega
    refine ⟨f,s,?_,?_⟩
    · unfold mass
      omega
    · simp only [residue,price,direct]
      omega

theorem oneChain (t : Tree) :
    price t = direct t ↔ mixed t = chain t := by
  have := tickets t
  omega

theorem zeroFork (l r : Tree) :
    price (.fork l r) = 0 ↔
    (price l = 0 ∧ mass r = 0) ∨ (mass l = 0 ∧ price r = 0) := by
  simp only [price]
  omega

theorem debt (x : Tree) : mixed x = 0 ∨ 1 ≤ chain x := by
  induction x with
  | leaf a b => simp [mixed]
  | fork l r il ir =>
    simp only [mixed,chain]
    omega

theorem residueDirect (t : Tree) : direct (residue t) = 0 := by
  induction t with
  | leaf a b => simp only [direct,residue]; omega
  | fork l r il ir => simp [residue,direct,il,ir]

theorem additive (t : Tree) (n : Nat)
    (size : first (residue t) + second (residue t) ≤ 2*n) :
    price t ≤ direct t + (n-1) := by
  have r := removeDirect t
  have u := tickets (residue t)
  have z := debt (residue t)
  have h := residueDirect t
  unfold mass at u
  omega

example : (256-77)^2-(256-3^4)^2 = 1416 := by decide

#print axioms tickets
#print axioms removeDirect
#print axioms oneChain
#print axioms zeroFork
#print axioms debt
#print axioms additive
end C90.PathPrices
