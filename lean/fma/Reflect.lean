import Rotation
import Count

/- Reflect short schedule. Index k = log₂ N − 2 in the inventory,
   i = log₂ N − 4 in the scalar recurrence. Each link or extra
   eight-point substitution saves one gate. This is a cost semantics;
   no claim about the solvability of the emitter's parity constraints. -/
namespace ReflectFFT

structure Stock where
  raw : Nat
  links : Nat
  extra : Nat
deriving DecidableEq, Repr

def Stock.cost (s : Stock) := s.raw - (s.links + s.extra)
def Stock.valid (s : Stock) := s.links + s.extra ≤ s.raw

def combine (a b : Stock) : Stock :=
  ⟨a.raw + b.raw, a.links + b.links, a.extra + b.extra⟩

structure Layer where
  real : Stock
  pair : Stock
  root : Stock
deriving DecidableEq, Repr

-- r = N/4, e = 1 only when the odd child has length eight.
def extend (r e : Nat) (even odd : Stock) : Layer :=
  let child := combine even odd
  let twice := combine child child
  let boundary := 2 - 2*e
  let one : Stock := ⟨2 + 4 + 12*(r/2-1), 1-e, 0⟩
  let paired : Stock := ⟨2*one.raw + 8*r,
    (r-1) + 2 + (r-2) + (2*r-1) + boundary, 0⟩
  let top : Stock := ⟨paired.raw-4,
    (r-2) + (r-2) + (2*r-2) + boundary, 0⟩
  ⟨combine child one, combine twice paired, combine twice top⟩

def layer : Nat → Layer
  | 0 => ⟨⟨6,0,0⟩, ⟨20,3,0⟩, ⟨16,0,0⟩⟩
  | 1 => ⟨⟨20,1,0⟩, ⟨56,9,1⟩, ⟨52,5,0⟩⟩
  | k+2 => extend (2^(k+2)) (if k = 1 then 1 else 0)
      (layer (k+1)).real (layer k).pair

def Good (a : Layer) := a.real.valid ∧ a.pair.valid ∧ a.root.valid

theorem valid (k : Nat) : Good (layer k) := by
  suffices Good (layer k) ∧ Good (layer (k+1)) from this.1
  induction k with
  | zero => simp [Good, Stock.valid, layer]
  | succ k ih =>
    refine ⟨ih.2, ?_⟩
    rw [layer]
    have hp := Nat.two_pow_pos k
    simp only [Good, extend, combine, Stock.valid, Nat.pow_succ] at *
    split <;> omega

def T (i : Nat) := (layer (i+2)).root.cost
def R (i : Nat) := (layer (i+2)).real.cost

theorem collapse (i : Nat) :
    T i = (layer (i+2)).pair.cost ∧ T i = 2*R i + 2^(i+4) + 2 := by
  have h := valid i
  have g := valid (i+1)
  have hp := Nat.two_pow_pos i
  unfold T R
  rw [layer]
  simp only [Good, extend, combine, Stock.valid, Stock.cost, Nat.pow_succ] at *
  split <;> omega

theorem step (i : Nat) :
    T (i+2) + 14 = T (i+1) + 2*T i + 14*2^(i+4) := by
  have h := (collapse i).1
  have g := (collapse (i+1)).2
  have h₀ := valid (i+2)
  have h₁ := valid (i+3)
  have hp := Nat.two_pow_pos i
  conv => lhs; lhs; unfold T; rw [layer]
  simp only [Good, extend, combine, Stock.valid, Stock.cost, R, Nat.pow_succ,
    Nat.reduceEqDiff, ite_false, Nat.add_assoc, Nat.reduceAdd] at *
  omega

def simple : Nat → Nat
  | 0 => 124
  | 1 => 316
  | i+2 => simple (i+1) + 2 * simple i + 14 * 2^(i+4) - 14

theorem compact (i : Nat) : T i = simple i := by
  suffices T i = simple i ∧ T (i+1) = simple (i+1) from this.1
  induction i with
  | zero => decide
  | succ i ih =>
    refine ⟨ih.2, ?_⟩
    rw [simple, ← ih.1, ← ih.2]
    have := step i
    change T (i+2) = _
    omega

def formula (m : Nat) : Int :=
  (168 * (m : Int) - 145) * 2^m + 504 - 8 * (-1 : Int)^m

private theorem advance (m : Nat) :
    formula (m+2) + 72*14 =
    formula (m+1) + 2*formula m + 72*14*2^m := by
  simp only [formula, Int.pow_succ, Int.natCast_add]
  grind

theorem exactCost (i : Nat) : 72 * (T i : Int) = formula (i+4) := by
  suffices ∀ j, 72 * (T j : Int) = formula (j+4) ∧
      72 * (T (j+1) : Int) = formula (j+4+1) from (this i).1
  intro j
  induction j with
  | zero => decide
  | succ j ih =>
    refine ⟨by rw [show j+1+4 = j+4+1 by omega]; exact ih.2, ?_⟩
    rw [show j.succ+4+1 = j+4+2 by omega]
    have a := advance (j+4)
    have b := congrArg Int.ofNat (step j)
    simp only [Int.ofNat_eq_natCast, Int.natCast_add, Int.natCast_mul, Int.natCast_pow] at b
    change 72 * (T (j+2) : Int) = _
    grind

theorem linearTerm (i : Nat) :
    let m := i+4
    let err := 72 * (T i : Int) - (168 * (m : Int) - 145) * 2^m
    err = 496 ∨ err = 512 := by
  have sign (m : Nat) : (-1 : Int)^m = 1 ∨ (-1 : Int)^m = -1 := by
    induction m with
    | zero => exact .inl rfl
    | succ m ih => rw [Int.pow_succ]; omega
  simp only [exactCost, formula]
  have := sign (i+4)
  omega

#print axioms compact
#print axioms exactCost
#print axioms linearTerm
end ReflectFFT

namespace ReflectFFT
open FmaFFT.Rotation
variable {K : Type} [Lean.Grind.CommRing K]

-- Input order x,y,z,w. Both variants return A and a scaled B.
def block (direct plus : Bool) (t s : K) : Program K 9 :=
  let e : K := sign plus
  let p := Program.input.fma t 1 true 0
  let r := p.fma (-t) 3 true 4
  if direct then
    let d := r.fma (e*t) 0 true 1
    let a := d.fma (e*(1+t*t)) 5 true 0
    a.fma (-(1+t*t)) 4 true 1
  else
    let d := r.fma (-e*s) 0 true 1
    let a := d.fma (e*(t+s)) 6 true 0
    a.fma (t+s) 5 false 1

theorem fiveGates (direct plus : Bool) (t s : K) :
    (block direct plus t s).gates = 5 := by cases direct <;> rfl

theorem localOutputs (direct plus : Bool) (t s x y z w : K)
    (inv : s*t = 1) :
    let e : K := sign plus
    let v := (block direct plus t s).eval (inputs x y z w)
    v 1 = (x+t*y) + e*(z+t*w) ∧
    v 0 = (if direct then t else s) * ((y-t*x) + e*(w-t*z)) := by
  cases direct
  · change sign plus*(t+s)*w + 1*(-sign plus*s*(-t*z+1*w)+1*(t*y+1*x)) = _ ∧
      (t+s)*y + -1*(-sign plus*s*(-t*z+1*w)+1*(t*y+1*x)) = _
    grind
  · change (sign plus*(1+t*t)*z + 1*(sign plus*t*(-t*z+1*w)+1*(t*y+1*x))) = _ ∧
      (-(1+t*t)*x + 1*(sign plus*t*(-t*z+1*w)+1*(t*y+1*x))) = _
    grind

#print axioms fiveGates
#print axioms localOutputs
end ReflectFFT

namespace ReflectFFT

-- Direct statement in the usual exponent m, including the 8-point base.
def complexCost (m : Nat) := (layer (m-2)).root.cost

theorem sevenThirds (m : Nat) (hm : 3 ≤ m) :
    72 * (complexCost m : Int) =
      (168 * (m : Int) - 145) * 2^m + 504 - 8 * (-1 : Int)^m := by
  by_cases h : m = 3
  · subst m; decide
  obtain ⟨k, rfl⟩ : ∃ k, m = k+4 := ⟨m-4, by omega⟩
  exact exactCost k

theorem realExact (i : Nat) :
    144 * (R i : Int) =
      (168 * ((i+4 : Nat) : Int) - 217) * 2^(i+4) + 360 - 8 * (-1 : Int)^(i+4) := by
  have a := exactCost i
  have b := congrArg Int.ofNat (collapse i).2
  simp only [Int.ofNat_eq_natCast, Int.natCast_add, Int.natCast_mul, Int.natCast_pow] at b
  unfold formula at a
  grind

#print axioms sevenThirds
#print axioms realExact
end ReflectFFT

namespace ReflectFFT

-- Compare the two models at the same exponent, without rounding division.
theorem bridgeSaving (i : Nat) :
    48 * ((FmaFFT.refined i : Int) - T i) =
      19 * (2 : Int)^(i+4) - 216 + 56 * (-1 : Int)^(i+4) := by
  have a := FmaFFT.refinedExact i
  have b := exactCost i
  unfold formula at b
  grind

theorem strictlyFewer (i : Nat) : T i < FmaFFT.refined i := by
  have h := bridgeSaving i
  have hn : 16 ≤ (2 : Int)^(i+4) := by
    have : 1 ≤ (2 : Int)^i := Int.pow_pos (by decide)
    rw [Int.pow_add]
    omega
  have sign (m : Nat) : (-1 : Int)^m = 1 ∨ (-1 : Int)^m = -1 := by
    induction m with
    | zero => exact .inl rfl
    | succ m ih => rw [Int.pow_succ]; omega
  have := sign (i+4)
  omega

#print axioms bridgeSaving
#print axioms strictlyFewer
end ReflectFFT
