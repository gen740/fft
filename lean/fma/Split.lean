import Std

/- A Fourier bin is a finite polynomial evaluated at w^k.
   The split only needs the indicated root equations. -/
namespace FmaFFT
open Lean.Grind
variable {R : Type} [CommRing R]

def evalAt (x : Nat → R) (z : R) : Nat → R
  | 0 => 0
  | n+1 => evalAt x z n + x n * z^n

def bin (n : Nat) (x : Nat → R) (w : R) (k : Nat) : R :=
  evalAt x (w^k) n

private theorem powTimes (a : R) (m n : Nat) : a^(m*n) = (a^m)^n := by
  induction n with
  | zero => rw [Nat.mul_zero, Semiring.pow_zero, Semiring.pow_zero]
  | succ n ih => rw [Nat.mul_succ, Semiring.pow_add, ih, Semiring.pow_succ]

private theorem halves (x : Nat → R) (z : R) (n : Nat) :
    evalAt x z (2*n) = evalAt (fun j => x (2*j)) (z^2) n +
      z * evalAt (fun j => x (2*j+1)) (z^2) n := by
  induction n with
  | zero => simp only [evalAt]; grind
  | succ n ih =>
    rw [Nat.mul_succ, evalAt, evalAt, ih, evalAt.eq_2, evalAt.eq_2]
    rw [Semiring.pow_succ z (2*n), powTimes z 2 n]
    grind

private theorem firstTerm (x : Nat → R) (z : R) (n : Nat) :
    evalAt x z (n+1) = x 0 + z * evalAt (fun j => x (j+1)) z n := by
  induction n with
  | zero => simp only [evalAt, Semiring.pow_zero]; grind
  | succ n ih => rw [evalAt, ih, evalAt.eq_2, Semiring.pow_succ]; grind

/-- Rotate the 4j+3 subsequence right by one, so the first index is 4r−1. -/
def minusOne (x : Nat → R) (r : Nat) (j : Nat) : R :=
  x (4*(if j = 0 then r-1 else j-1)+3)

private theorem rotate (x : Nat → R) (z : R) (r : Nat) (hr : 0 < r) (hz : z^r = 1) :
    evalAt (minusOne x r) z r = z * evalAt (fun j => x (4*j+3)) z r := by
  cases r with
  | zero => omega
  | succ n =>
    rw [firstTerm, evalAt.eq_2]
    simp only [minusOne, Nat.succ_ne_zero, ite_false, ite_true, Nat.add_sub_cancel]
    rw [Semiring.pow_succ] at hz
    grind

theorem splitBin (x : Nat → R) (r : Nat) (hr : 0 < r)
    (z v : R) (hz : z^(4*r) = 1) (hv : z*v = 1) :
    evalAt x z (4*r) =
      evalAt (fun j => x (2*j)) (z^2) (2*r) +
      (z * evalAt (fun j => x (4*j+1)) (z^4) r +
       v * evalAt (minusOne x r) (z^4) r) := by
  rw [powTimes] at hz
  rw [show 4*r = 2*(2*r) by omega, halves, halves (fun j => x (2*j+1))]
  have e : (fun j => x (2*(2*j)+1)) = (fun j => x (4*j+1)) :=
    funext fun j => congrArg x (by omega)
  have f : (fun j => x (2*(2*j+1)+1)) = (fun j => x (4*j+3)) :=
    funext fun j => congrArg x (by omega)
  rw [e, f, show (z^2)^2 = z^4 by grind, rotate x _ _ hr hz]
  grind

private theorem periodic (w : R) (r k : Nat) (h : w^(4*r) = 1) :
    (w^k)^(4*r) = 1 := by
  rw [← powTimes, Nat.mul_comm, powTimes, h, Semiring.one_pow]

private theorem atPair (x : Nat → R) (r k : Nat) (hr : 0 < r)
    (w z v : R) (hw : w^(2*r) = -1) (hz : w^k = z) (hv : z*v = 1) :
    let E := bin (2*r) (fun j => x (2*j)) (w^2) k
    let D := bin r (fun j => x (4*j+1)) (w^4) k
    let G := bin r (minusOne x r) (w^4) k
    bin (4*r) x w k = E + (z*D + v*G) ∧
    bin (4*r) x w (k+2*r) = E - (z*D + v*G) := by
  have h : w^(4*r) = 1 := by
    rw [show 4*r = 2*r+2*r by omega, Semiring.pow_add, hw]
    grind
  have ht : w^(k+2*r) = -z := by rw [Semiring.pow_add, hw, hz]; grind
  have h₂ : (w^2)^k = z^2 := by rw [← powTimes, Nat.mul_comm, powTimes, hz]
  have h₄ : (w^4)^k = z^4 := by rw [← powTimes, Nat.mul_comm, powTimes, hz]
  have p := splitBin x r hr _ v (periodic w r k h) (by rw [hz]; exact hv)
  have q := splitBin x r hr _ (-v) (periodic w r (k+2*r) h) (by rw [ht]; grind)
  rw [hz] at p
  rw [ht, show (-z)^2 = z^2 by grind, show (-z)^4 = z^4 by grind] at q
  dsimp only [bin]
  rw [hz, ht, h₂, h₄, p, q]
  grind

/-- The four natural-order outputs of the conjugate-pair split.
    At each bin, i is the quarter turn and α,β describe the unit twiddle. -/
theorem fourBins (x : Nat → R) (r k : Nat) (hr : 0 < r)
    (w i α β : R) (hi : i^2 = -1) (hw : w^r = i)
    (hz : w^k = α + i*β) (unit : α^2 + β^2 = 1) :
    let E := bin (2*r) (fun j => x (2*j)) (w^2)
    let D := bin r (fun j => x (4*j+1)) (w^4) k
    let G := bin r (minusOne x r) (w^4) k
    let P := α*(D+G) + i*β*(D-G)
    let Q := -β*(D+G) + i*α*(D-G)
    let X := bin (4*r) x w
    X k = E k + P ∧ X (k+r) = E (k+r) + Q ∧
    X (k+2*r) = E k - P ∧ X (k+3*r) = E (k+r) - Q := by
  have h : w^(2*r) = -1 := by rw [Nat.mul_comm, powTimes, hw, hi]
  have hp : (α+i*β)*(α-i*β) = 1 := by grind
  have ht : w^(k+r) = -β+i*α := by rw [Semiring.pow_add, hw, hz]; grind
  have hq : (-β+i*α)*(-β-i*α) = 1 := by grind
  have period : (w^4)^(k+r) = (w^4)^k := by
    have u : (w^4)^r = 1 := by
      rw [← powTimes, show 4*r = 2*r+2*r by omega, Semiring.pow_add, h]
      grind
    rw [Semiring.pow_add, u, Semiring.mul_one]
  have p := atPair x r k hr w _ _ h hz hp
  have q := atPair x r (k+r) hr w _ _ h ht hq
  have cycle (a : Nat → R) : bin r a (w^4) (k+r) = bin r a (w^4) k := by
    unfold bin
    rw [period]
  dsimp only at p q ⊢
  rw [cycle, cycle, show k+r+2*r = k+3*r by omega] at q
  rw [p.1, p.2, q.1, q.2]
  grind

/-- Two- and four-point base butterflies, in natural frequency order. -/
theorem twoBins (x : Nat → R) :
    bin 2 x (-1) 0 = x 0 + x 1 ∧ bin 2 x (-1) 1 = x 0 - x 1 := by
  simp only [bin, evalAt, Semiring.pow_zero, Semiring.pow_one]
  grind

theorem baseFour (x : Nat → R) (i : R) (hi : i^2 = -1) :
    let a := x 0 + x 2
    let b := x 1 + x 3
    let c := x 0 - x 2
    let d := i * (x 1 - x 3)
    let X := bin 4 x i
    X 0 = a + b ∧ X 1 = c + d ∧ X 2 = a - b ∧ X 3 = c - d := by
  simp only [bin, evalAt, Semiring.pow_zero, Semiring.pow_one]
  grind

/-- The root equation required at a child of length 4q is inherited
    by raising the parent's root to the stride of that subsequence. -/
theorem childQuarter (w i : R) (stride q : Nat) (h : w^(stride*q) = i) :
    (w^stride)^q = i := by
  rw [← powTimes, h]

/-- Every output comes from a merge at exactly one index below r. -/
def coversBin (r j k : Nat) : Prop :=
  k = j ∨ k = j+r ∨ k = j+2*r ∨ k = j+3*r

theorem binCoverage (r k : Nat) (h : k < 4*r) :
    ∃ j, j < r ∧ coversBin r j k ∧ ∀ l, l < r → coversBin r l k → l = j := by
  unfold coversBin
  by_cases p : k < r
  · exact ⟨k, p, by omega, by omega⟩
  by_cases q : k < 2*r
  · exact ⟨k-r, by omega, by omega, by omega⟩
  by_cases t : k < 3*r
  · exact ⟨k-2*r, by omega, by omega, by omega⟩
  exact ⟨k-3*r, by omega, by omega, by omega⟩

#print axioms baseFour
#print axioms binCoverage
#print axioms fourBins
end FmaFFT
