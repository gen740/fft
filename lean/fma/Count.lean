import Std

/- Arithmetic schedules for bridge/SHORT-PROOF.md. Each pair has two
   one-gate outputs from the interior, one of which a parent may omit.
   This file counts the schedule. It does not define the DFT semantics. -/
namespace FmaFFT

structure Plan where
  interior : Nat
  pairs : Nat

def Plan.full (p : Plan) := p.interior + 2 * p.pairs
def Plan.keep (p : Plan) := p.interior + p.pairs

-- r is the odd child length. Across the two real coordinates there
-- are r pairs of frequencies separated by r/2.
def merge (even odd : Plan) : Plan :=
  let r := odd.pairs
  let sums := 3 * r
  let rotations := 2 + 5 * (r - 1)
  ⟨even.full + 2 * odd.keep + sums + rotations, 4 * r⟩

-- Index k denotes a transform of length 2^(k+1).
def plan : Nat → Plan
  | 0 => ⟨0, 2⟩
  | 1 => ⟨8, 4⟩
  | k+2 => merge (plan (k+1)) (plan k)

private theorem twoSteps (P : Nat → Prop) (p : P 0) (q : P 1)
    (step : ∀ k, P k → P (k+1) → P (k+2)) (k : Nat) : P k := by
  suffices P k ∧ P (k+1) from this.1
  induction k with
  | zero => exact ⟨p,q⟩
  | succ k ih => exact ⟨ih.2, step k ih.1 ih.2⟩

theorem pairCount (k : Nat) : (plan k).pairs = 2^(k+1) := by
  apply twoSteps (fun i => (plan i).pairs = 2^(i+1)) (by decide) (by decide) _ k
  intro i h _
  change 4 * (plan i).pairs = 2^(i+1+2)
  rw [h, Nat.pow_add 2 (i+1) 2]
  omega

def simple (k : Nat) := (plan k).full

theorem mergeCost (k : Nat) :
    simple (k+2) + 3 = simple (k+1) + 2 * simple k + 14 * 2^(k+1) := by
  have hp := Nat.two_pow_pos (k+1)
  unfold simple
  rw [plan]
  simp only [merge, Plan.full, Plan.keep, pairCount]
  omega

-- The refinement saves one gate per real coordinate at the equal angle.
-- Index k now denotes length 2^(k+4). The two seed costs are supplied
-- by the finite circuits, checked separately with proof_steps.py --bases.
def equalMerge (even odd : Plan) : Plan :=
  let p := merge even odd
  ⟨p.interior - 2, p.pairs⟩

def finePlan : Nat → Plan
  | 0 => ⟨127 - 2*16, 16⟩
  | 1 => ⟨323 - 2*32, 32⟩
  | k+2 => equalMerge (finePlan (k+1)) (finePlan k)

theorem finePairCount (k : Nat) : (finePlan k).pairs = 2^(k+4) := by
  apply twoSteps (fun i => (finePlan i).pairs = 2^(i+4)) (by decide) (by decide) _ k
  intro i h _
  change 4 * (finePlan i).pairs = 2^(i+4+2)
  rw [h, Nat.pow_add 2 (i+4) 2]
  omega

def refined (k : Nat) := (finePlan k).full

theorem refinedCost (k : Nat) :
    refined (k+2) + 5 = refined (k+1) + 2 * refined k + 14 * 2^(k+4) := by
  have hp := Nat.two_pow_pos (k+4)
  unfold refined
  rw [finePlan]
  simp only [equalMerge, merge, Plan.full, Plan.keep, finePairCount]
  omega

-- Solve both recurrences over the integers. The multiplier 6q clears
-- denominators, so the ratio of leading coefficients is 14q/(6q).
private def rhs (q a d s : Int) (m : Nat) : Int :=
  (14*q*m - a) * 2^m + 3*q*d + s * (-1)^m

private theorem next (q a d s : Int) (m : Nat) :
    rhs q a d s (m+2) =
      rhs q a d s (m+1) + 2 * rhs q a d s m + 6*q*(14 * 2^m - d) := by
  simp only [rhs, Int.pow_succ, Int.natCast_add]
  grind

private theorem closed (f : Nat → Nat) (b d : Nat) (q a s : Int)
    (p : 6*q*f 0 = rhs q a d s b)
    (r : 6*q*f 1 = rhs q a d s (b+1))
    (step : ∀ k, f (k+2) + d = f (k+1) + 2*f k + 14*2^(k+b))
    (k : Nat) : 6*q*f k = rhs q a d s (k+b) := by
  apply twoSteps (fun i => 6*q*f i = rhs q a d s (i+b))
    (by rw [Nat.zero_add]; exact p) (by rw [Nat.add_comm 1 b]; exact r) _ k
  intro i h0 h1
  rw [show i+1+b=i+b+1 by omega] at h1
  rw [show i+2+b=i+b+2 by omega, next]
  have e := congrArg Int.ofNat (step i)
  simp only [Int.ofNat_eq_natCast, Int.natCast_add, Int.natCast_mul, Int.natCast_pow] at e
  rw [← h0, ← h1]
  grind

theorem simpleExact (k : Nat) :
    18 * (simple k : Int) =
      (42 * ((k+1 : Nat) : Int) - 19) * 2^(k+1) + 27 + (-1 : Int)^(k+1) := by
  have h := closed simple 1 3 3 19 1 (by decide) (by decide) mergeCost k
  simp only [rhs, Int.one_mul] at h
  exact h

theorem refinedExact (k : Nat) :
    144 * (refined k : Int) =
      (336 * ((k+4 : Nat) : Int) - 233) * 2^(k+4) + 360 + 152 * (-1 : Int)^(k+4) := by
  have h := closed refined 4 5 24 233 152 (by decide) (by decide) refinedCost k
  exact h

example : simple 9 = 22814 ∧ refined 6 = 22240 := by decide

private theorem parity (n : Nat) : (-1 : Int)^n = 1 ∨ (-1 : Int)^n = -1 := by
  induction n with
  | zero => exact .inl rfl
  | succ n ih => rw [Int.pow_succ]; omega

-- An explicit linear remainder for both schedules, with no division or limits.
-- At length N = 2^m this says 7mN - 6N ≤ 3T ≤ 7mN.
def SevenThirds (m cost : Nat) : Prop :=
  let n := (2 : Int)^m
  7 * (m : Int) * n - 6*n ≤ 3 * (cost : Int) ∧
  3 * (cost : Int) ≤ 7 * (m : Int) * n

private theorem leading (m : Nat) :
    7 * (m : Int) * 2^m = 7 * ((m : Int) * 2^m) := by grind

theorem simpleSevenThirds (k : Nat) : SevenThirds (k+1) (simple k) := by
  have h := simpleExact k
  have hm := parity (k+1)
  have hn : (2 : Int) ≤ 2^(k+1) := by
    have h₂ : 1 ≤ (2 : Int)^k := Int.pow_pos (by decide)
    rw [Int.pow_succ]
    omega
  unfold SevenThirds
  rw [Int.sub_mul, Int.mul_assoc 42] at h
  simp only [leading]
  omega

theorem refinedSevenThirds (k : Nat) : SevenThirds (k+4) (refined k) := by
  have h := refinedExact k
  have hm := parity (k+4)
  have hn : (16 : Int) ≤ 2^(k+4) := by
    have h₂ : 1 ≤ (2 : Int)^k := Int.pow_pos (by decide)
    rw [Int.pow_add]
    omega
  unfold SevenThirds
  rw [Int.sub_mul, Int.mul_assoc 336] at h
  simp only [leading]
  omega

#print axioms simpleSevenThirds
#print axioms refinedSevenThirds

#print axioms simpleExact
#print axioms refinedExact
end FmaFFT
