import AllPowers

/-! A finite straight-line program for the circuit theorem.
The first n inputs are real parts and the next n are imaginary parts.
A gate prepends a wire, as in Rotation.Program. Both operands have
bounded addresses in the preceding register file. -/

namespace ReflectFFT.Full
open Lean.Grind FmaFFT FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {R : Type} [CommRing R] [Scalars R] {n t : Nat}

inductive Code (R : Type) [CommRing R] [Scalars R] (n : Nat) : Nat → Type
  | inputs : Code R n 0
  | fma {g : Nat} (prev : Code R n g) (c : R) (hc : ok c)
      (src : Fin (n+n+g)) (pos : Bool) (acc : Fin (n+n+g)) : Code R n (g+1)

def Code.eval {t : Nat} (v : Samples R) : Code R n t → Fin (n+n+t) → R
  | .inputs => fun i => if i.val < n then (v i.val).1 else (v (i.val-n)).2
  | .fma prev c _ src pos acc =>
    let w := prev.eval v
    Fin.cases (c * w src + Rotation.sign pos * w acc) w

-- Count instructions structurally, independently of the recurrence.
def Code.gates {t : Nat} : Code R n t → Nat
  | .inputs => 0
  | .fma prev _ _ _ _ _ => prev.gates + 1

theorem Code.length (p : Code R n t) : p.gates = t := by
  induction p with
  | inputs => rfl
  | fma _ _ _ _ _ _ ih => rw [Code.gates,ih]

-- Realize the entire context at once. This retains sharing when many
-- output expressions name the same wire.
theorem addresses {B : Ctx (Samples R) R} (r : Run (initial R n) t B) :
    ∃ p : Code R n t, ∀ w, B w → ∃ i, ∀ v, p.eval v i = w v := by
  induction r with
  | nil =>
    refine ⟨.inputs, ?_⟩
    rintro _ ⟨j,hj,rfl|rfl⟩
    · exact ⟨⟨j,by omega⟩, fun v => by simp [Code.eval,hj]⟩
    · refine ⟨⟨n+j,by omega⟩, fun v => ?_⟩
      simp [Code.eval,show ¬ n+j<n by omega]
  | snoc _ x y pos c hc ih =>
    obtain ⟨p,h⟩ := ih
    obtain ⟨a,ha⟩ := h _ x
    obtain ⟨b,hb⟩ := h _ y
    refine ⟨p.fma c hc b pos a, ?_⟩
    rintro w (hw|rfl)
    · obtain ⟨i,hi⟩ := h w hw
      exact ⟨i.succ,fun v => by simp [Code.eval,hi]⟩
    · exact ⟨0,fun v => by simp [Code.eval,ha,hb]⟩

namespace Circle
variable (D : Circle R)

/-- Both output address tables are fixed before the input is given.
    Reading the result involves no arithmetic. -/
theorem indexedDFT (m : Nat) :
    ∃ (p : Code R (2^m) (count m))
      (out : Fin (2^m) → Fin (2^m+2^m+count m) × Fin (2^m+2^m+count m)),
      p.gates = count m ∧
      (3 ≤ m → 72*(p.gates : Int) =
        (168*(m : Int)-145)*2^m + 504 - 8*(-1 : Int)^m) ∧
      ∀ v : Samples R, (∀ j, j < 2^m → ok (v j).1 ∧ ok (v j).2) →
        ∀ k : Fin (2^m),
          let w := p.eval v
          let z := bin (2^m) (fun j => (v j).1 + D.i*(v j).2) (D.root m) k.val
          w (out k).1 = D.re z ∧ w (out k).2 = D.im z := by
  obtain ⟨t,B,r,e,c,h⟩ := D.allPowers m
  subst t
  obtain ⟨p,u⟩ := addresses r
  have both (k : Fin (2^m)) :
      ∃ ij : Fin (2^m+2^m+count m) × Fin (2^m+2^m+count m),
        ∀ v : Samples R, (∀ j, j < 2^m → ok (v j).1 ∧ ok (v j).2) →
          let z := bin (2^m) (fun j => (v j).1 + D.i*(v j).2) (D.root m) k.val
          p.eval v ij.1 = D.re z ∧ p.eval v ij.2 = D.im z := by
    obtain ⟨a,b,ha,hb,g⟩ := h k.val k.isLt
    obtain ⟨i,hi⟩ := u _ ha
    obtain ⟨j,hj⟩ := u _ hb
    exact ⟨(i,j), fun v hv => ⟨(hi v).trans (g v hv).1, (hj v).trans (g v hv).2⟩⟩
  exact ⟨p,fun k => Classical.choose (both k),p.length,by rw [p.length]; exact c,
    fun v hv k => Classical.choose_spec (both k) v hv⟩

theorem exampleCounts : count 0 = 0 ∧ count 1 = 4 ∧ count 2 = 16 ∧ count 3 = 47 ∧
    count 10 = 21838 ∧ count 16 = 2314702 := by
  have a := sevenThirds 10 (by decide)
  have b := sevenThirds 16 (by decide)
  change 72 * (complexCost 10 : Int) = 1572336 at a
  change 72 * (complexCost 16 : Int) = 166658544 at b
  refine ⟨rfl,rfl,rfl,by decide,?_⟩
  change complexCost 10 = 21838 ∧ complexCost 16 = 2314702
  omega

#print axioms indexedDFT
#print axioms exampleCounts
end Circle
end ReflectFFT.Full
