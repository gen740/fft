import Assemble

namespace FmaFFT.Circuit
open Lean.Grind
variable {R I : Type} [CommRing R] [Scalars R]
variable (t : RootTable R)

-- Only constants are supplied here, independently of all input wires.
def Factors := ∀ d, Angles (t.α d) (t.β d) (2^(d+1))

def OpenCircuit (I : Type) (d : Nat) :=
  ∀ (A : Ctx I R) (x : Nat → W I R), (∀ k, k < 2^(d+1) → Have A t.i (x k)) →
    ∃ B, Run A (plan d).interior B ∧
      Frame B t.i (2^d) (FT (2^(d+1)) x (t.ρ d))

private theorem pairs (d : Nat) : (plan d).pairs = 2^d*2 := by
  rw [pairCount,Nat.pow_succ]

theorem materialize {d : Nat} (a : OpenCircuit t I d)
    (A : Ctx I R) (x : Nat → W I R) (input : ∀ k, k < 2^(d+1) → Have A t.i (x k)) :
    ∃ B, Run A (simple d) B ∧
      ∀ k, k < 2^(d+1) → Have B t.i (FT (2^(d+1)) x (t.ρ d) k) := by
  obtain ⟨_,p,h⟩ := a A x input
  obtain ⟨_,q,g⟩ := expand h
  have cost : simple d = (plan d).interior + 2^d*4 := by
    unfold simple Plan.full
    rw [pairs]; omega
  rw [cost]
  exact ⟨_,p.seq q, fun k hk => g k (by rw [Nat.pow_succ] at hk; omega)⟩

theorem openAll (f : Factors t) (d : Nat) : OpenCircuit t I d := by
  have hi : t.i^2 = -1 := by rw [← t.four, t.square 0,t.two]
  suffices OpenCircuit t I d ∧ OpenCircuit t I (d+1) from this.1
  induction d with
  | zero =>
    constructor
    · intro A x a
      rw [t.two]
      refine ⟨A,Run.nil,?_⟩
      intro k hk
      have : k = 0 := by omega
      subst k
      exact butterfly (a 0 (by decide)) (a 1 (by decide)).scale
        (fun j => (twoBins (fun l => x l j)).1) (fun j => (twoBins (fun l => x l j)).2)
    · intro A x a
      rw [t.four]; exact four hi a
  | succ d ih =>
    refine ⟨ih.2,?_⟩
    intro A x input
    let r := 2^(d+1)
    have hr : 0 < r := Nat.two_pow_pos _
    have size : 2^(d+2+1) = 4*r := by
      change 2^(d+1+1+1) = 4*r
      rw [Nat.pow_succ,Nat.pow_succ _ (d+1)]; unfold r; omega
    have half : 2^(d+2) = 2*r := by rw [Nat.pow_succ,Nat.mul_comm]
    have hpow : r = 2*2^d := by unfold r; rw [Nat.pow_succ,Nat.mul_comm]
    change ∀ k, k < 2^(d+2+1) → _ at input
    rw [size] at input
    obtain ⟨_,p,e⟩ := materialize t ih.2 A (ev x) (by
      intro j hj; apply input; change j < 2^(d+2) at hj; omega)
    obtain ⟨_,a,l⟩ := ih.1 A (left x) (by intro j hj; apply input; change j < r at hj; omega)
    obtain ⟨_,b,g⟩ := ih.1 A (right x r) (by
      intro j hj; apply input; change j < r at hj; split <;> omega)
    obtain ⟨_,ab,u,v⟩ := a.both b
    obtain ⟨_,c,k⟩ := collect (l.up u) (g.up v)
    have ang := f d
    rw [show 2^(d+1) = 2*2^d from hpow] at ang
    obtain ⟨_,s,o⟩ := turns hi (Nat.two_pow_pos d) ang k
    obtain ⟨_,all,y,z⟩ := p.both ((ab.seq c).seq s)
    have cost : (plan (d+2)).interior = simple (d+1) +
        (((plan d).interior+(plan d).interior+2^d*10)+(2+(2*2^d-1)*5)) := by
      rw [plan]
      simp only [merge,Plan.keep,pairs,simple]
      omega
    change ∃ B, Run A (plan (d+2)).interior B ∧
      Frame B t.i (2^(d+2)) (FT (2^(d+2+1)) x (t.ρ (d+2)))
    rw [cost,half,size]
    refine ⟨_,all,assemble hi hr (t.quarter d) (t.phase d) (t.unit d) ?_ ?_⟩
    · intro j hj
      rw [t.square,← half]
      exact (e j (by omega)).up y
    · intro j hj
      rw [show (t.ρ (d+2))^4 = ((t.ρ (d+2))^2)^2 by grind,t.square,t.square]
      exact (o j (by omega)).up z

-- All pairs of independent scalar inputs; no outputs or constants in the context.
abbrev Samples (R : Type) := Nat → R × R

def initial (R : Type) (n : Nat) : Ctx (Samples R) R :=
  fun v => ∃ j, j < n ∧ (v = (fun x => (x j).1) ∨ v = (fun x => (x j).2))

def signal (i : R) (k : Nat) : W (Samples R) R :=
  fun x => (x k).1 + i*(x k).2

theorem bridgeCircuit (f : Factors t) (d : Nat) :
    ∃ (cost : Nat) (B : Ctx (Samples R) R),
      Run (initial R (2^(d+1))) cost B ∧
      (∀ k, k < 2^(d+1) → Have B t.i (FT (2^(d+1)) (signal t.i) (t.ρ d) k)) ∧
      18 * (cost : Int) = (42 * ((d+1 : Nat) : Int) - 19) * 2^(d+1) +
        27 + (-1 : Int)^(d+1) := by
  obtain ⟨B,r,h⟩ := materialize t (openAll t f d) (initial R (2^(d+1))) (signal t.i)
    (fun j hj => ⟨_,_,⟨j,hj,.inl rfl⟩,⟨j,hj,.inr rfl⟩,fun _ => rfl⟩)
  exact ⟨_,B,r,h,simpleExact d⟩

#print axioms bridgeCircuit
end FmaFFT.Circuit
