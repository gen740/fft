import Split
import Count

/-! Recursion on the transform size. Index d denotes length 2^(d+1).
The recursion specifies values of output bins, not the work of evaluating
each bin in isolation. The separate shared schedule is counted by plan. -/
namespace FmaFFT
open Lean.Grind

structure RootTable (R : Type) [CommRing R] where
  i : R
  ρ : Nat → R
  α : Nat → Nat → R
  β : Nat → Nat → R
  two : ρ 0 = -1
  four : ρ 1 = i
  square : ∀ d, (ρ (d+1))^2 = ρ d
  quarter : ∀ d, (ρ (d+2))^(2^(d+1)) = i
  phase : ∀ d j, j < 2^(d+1) → (ρ (d+2))^j = α d j + i * β d j
  unit : ∀ d j, j < 2^(d+1) → (α d j)^2 + (β d j)^2 = 1

variable {R : Type} [CommRing R] (t : RootTable R)

private def offset (r k : Nat) :=
  if k < r then k else if k < 2*r then k-r else if k < 3*r then k-2*r else k-3*r

def recursiveFFT : Nat → (Nat → R) → Nat → R
  | 0, x, k => if k = 0 then x 0 + x 1 else x 0 - x 1
  | 1, x, k =>
    let a := x 0 + x 2
    let b := x 1 + x 3
    let c := x 0 - x 2
    let d := t.i * (x 1 - x 3)
    if k = 0 then a+b else if k = 1 then c+d else if k = 2 then a-b else c-d
  | d+2, x, k =>
    let r := 2^(d+1)
    let j := offset r k
    let E := recursiveFFT (d+1) (fun l => x (2*l))
    let D := recursiveFFT d (fun l => x (4*l+1)) j
    let G := recursiveFFT d (minusOne x r) j
    let P := t.α d j * (D+G) + t.i * t.β d j * (D-G)
    let Q := -t.β d j * (D+G) + t.i * t.α d j * (D-G)
    if k < r then E j + P else if k < 2*r then E (j+r) + Q
    else if k < 3*r then E j - P else E (j+r) - Q

private def Correct (d : Nat) :=
  ∀ x k, k < 2^(d+1) → recursiveFFT t d x k = bin (2^(d+1)) x (t.ρ d) k

private theorem minusOneSquare : t.i^2 = -1 := by
  rw [← t.four, t.square 0, t.two]

private theorem step (d : Nat) (odd : Correct t d) (even : Correct t (d+1)) :
    Correct t (d+2) := by
  intro x k hk
  let r := 2^(d+1)
  let j := offset r k
  have h₂ : 2^(d+1+1) = 2*r := by rw [Nat.pow_succ, Nat.mul_comm]
  have h₄ : 2^(d+2+1) = 4*r := by rw [Nat.pow_succ, h₂]; omega
  rw [h₄] at hk ⊢
  have hj : j < r := by unfold j offset; grind
  have e0 : j < 2^(d+1+1) := by omega
  have e1 : j+r < 2^(d+1+1) := by omega
  have h := fourBins x r j (Nat.two_pow_pos _) (t.ρ (d+2)) t.i (t.α d j) (t.β d j)
    (minusOneSquare t) (t.quarter d) (t.phase d j hj) (t.unit d j hj)
  dsimp only at h
  have hroot : (t.ρ (d+2))^4 = t.ρ d := by
    rw [show (t.ρ (d+2))^4 = ((t.ρ (d+2))^2)^2 by grind, t.square, t.square]
  rw [hroot, t.square] at h
  rw [recursiveFFT]
  rw [odd _ j hj, odd _ j hj, even _ j e0, even _ (j+r) e1, h₂]
  split
  · have a : k = j := by unfold j offset; grind
    exact h.1.symm.trans (congrArg (bin (4*r) x (t.ρ (d+2))) a.symm)
  split
  · have a : k = j+r := by unfold j offset; grind
    exact h.2.1.symm.trans (congrArg (bin (4*r) x (t.ρ (d+2))) a.symm)
  split
  · have a : k = j+2*r := by unfold j offset; grind
    exact h.2.2.1.symm.trans (congrArg (bin (4*r) x (t.ρ (d+2))) a.symm)
  · have a : k = j+3*r := by unfold j offset; grind
    exact h.2.2.2.symm.trans (congrArg (bin (4*r) x (t.ρ (d+2))) a.symm)

theorem recursiveCorrect (d : Nat) :
    ∀ x k, k < 2^(d+1) → recursiveFFT t d x k = bin (2^(d+1)) x (t.ρ d) k := by
  suffices Correct t d ∧ Correct t (d+1) from this.1
  induction d with
  | zero =>
    constructor
    · intro x k hk
      have h := twoBins x
      rw [t.two]
      have : k = 0 ∨ k = 1 := by omega
      rcases this with rfl | rfl
      · exact h.1.symm
      · exact h.2.symm
    · intro x k hk
      have h := baseFour x t.i (minusOneSquare t)
      rw [t.four]
      have : k = 0 ∨ k = 1 ∨ k = 2 ∨ k = 3 := by omega
      rcases this with rfl | rfl | rfl | rfl
      · exact h.1.symm
      · exact h.2.1.symm
      · exact h.2.2.1.symm
      · exact h.2.2.2.symm
  | succ d ih => exact ⟨ih.2, step t d ih.1 ih.2⟩

theorem recursiveSevenThirds (d : Nat) :
    (∀ x k, k < 2^(d+1) → recursiveFFT t d x k = bin (2^(d+1)) x (t.ρ d) k) ∧
    SevenThirds (d+1) (simple d) :=
  ⟨recursiveCorrect t d, simpleSevenThirds d⟩

#print axioms recursiveSevenThirds
end FmaFFT
