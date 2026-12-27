import Reflect

/- A port has one role, even if several constraints mention it. Equations
   are classified by their ordered roles *before* evaluating their bits. -/
namespace ReflectFFT.Ports

inductive Role where
  | zero | base | even | left | right | dc (m : Nat)
deriving DecidableEq, Repr

open Role
def bit : Role → Nat
  | .base | .even | .left => 1
  | .zero | .right => 0
  | .dc m => (m/2)%2

theorem toggle (m : Nat) : bit (.dc (m+2)) + bit (.dc m) = 1 := by
  simp only [bit]; omega

abbrev Row := Nat × List Role

-- Parallel copies of an equation have identical roles. The last case
-- spans a paired odd child and its parent two exponents above it.
inductive Form : Row → Prop where
  | single : Form (0,[zero])
  | double : Form (0,[zero,zero])
  | quad : Form (0,[zero,zero,zero,zero])
  | seed : Form (1,[base,zero,zero,zero])
  | equal : Form (0,[left,left,zero,zero])
  | opposite : Form (1,[left,right,zero,zero])
  | endpoint : Form (0,[zero,zero,.dc 4,zero])
  | direct : Form (1,[zero,zero,left,zero])
  | reverse : Form (0,[zero,zero,right,zero])
  | positive : Form (1,[even,zero])
  | negative : Form (1,[zero,even])
  | cross (m : Nat) : Form (0,[even,.dc m,.dc (m+2),zero])

def Holds (r : Row) := (r.2.map bit).sum % 2 = r.1

theorem localParity {r : Row} (h : Form r) : Holds r := by
  cases h <;> simp [Holds, bit] <;> omega

-- Ports are link indices. A repeated index denotes the same Boolean,
-- not an independent existential choice for each occurrence.
abbrev Equation := Nat × List Nat
def classify (role : Nat → Role) (e : Equation) : Row := (e.1, e.2.map role)
def Meets (q : Nat → Nat) (e : Equation) := (e.2.map q).sum % 2 = e.1

theorem simultaneous (role : Nat → Role) (eqs : List Equation)
    (shape : ∀ e ∈ eqs, Form (classify role e)) :
    ∃ q : Nat → Nat, (∀ j, q j < 2) ∧ ∀ e ∈ eqs, Meets q e := by
  refine ⟨bit ∘ role,?_,?_⟩
  · intro j; simp only [Function.comp_apply]
    cases role j <;> simp [bit] <;> omega
  · intro e he
    have p := localParity (shape e he)
    simpa only [Holds, Meets, classify, List.map_map] using p

#print axioms simultaneous
end ReflectFFT.Ports

namespace ReflectFFT.Ports
open Role
inductive Kind where | real | pair | root
deriving DecidableEq

-- A list of row blocks: (multiplicity, XOR right side, roles).
abbrev Blocks := List (Nat × Row)
def Legal (bs : Blocks) := ∀ b ∈ bs, Form b.2

def boundary (m : Nat) (kind : Kind) : Blocks :=
  let r := 2^(m-2)
  let turn := [(r-2,0,[zero]),(if m = 4 then 4 else r-2,0,[zero,zero])]
  let endpoint := [(1,1,[zero,zero,left,zero])]
  match kind with
  | .real =>
    if m = 4 then [(1,0,[zero,zero])]
    else if m = 5 then []
    else (1,1,[even,zero]) :: (if m = 7 then [] else endpoint)
  | .pair =>
    if m = 5 then turn
    else
      let links := [(1,0,[zero,zero,zero,zero]),(2,1,[left,right,zero,zero])]
      let sides := if m = 4 then [(2,0,[zero,zero,.dc 4,zero])]
        else [(1,1,[even,zero]),(1,1,[zero,even]),(2,0,[even,.dc (m-2),.dc m,zero])] ++
          (if m = 7 then [] else endpoint ++ [(1,0,[zero,zero,right,zero])])
      turn ++ links ++ sides
  | .root =>
    if m = 5 then turn
    else turn ++ [(2,0,[left,left,zero,zero])] ++
      (if m = 4 then []
       else (2,1,[even,zero]) :: (if m = 7 then [] else [(2,1,[zero,zero,left,zero])]))

theorem boundaryLegal (m : Nat) (hm : 4 ≤ m) (k : Kind) : Legal (boundary m k) := by
  have cross : Form (0,[even,.dc (m-2),.dc m,zero]) := by
    have h := Form.cross (m-2)
    rw [Nat.sub_add_cancel (by omega : 2 ≤ m)] at h
    exact h
  intro b h
  cases k <;> simp only [boundary] at h
  all_goals repeat' split at h
  all_goals simp only [List.mem_append,List.mem_cons,List.not_mem_nil,or_false] at h
  all_goals repeat' first | apply False.elim h | (rcases h with h | h)
  all_goals first | exact cross | constructor

def system : Nat → Kind → Blocks
  | 0, _ => []
  | 1, .real => []
  | 1, .pair => [(1,0,[zero,zero,zero,zero]),(1,0,[zero,zero])]
  | 1, .root => [(1,1,[base,zero,zero,zero])]
  | k+2, mode =>
    let child := system (k+1) .real ++ system k .pair
    child ++ (if mode = .real then [] else child) ++ boundary (k+4) mode

theorem allDepths (k : Nat) (mode : Kind) : Legal (system k mode) := by
  suffices ∀ j, (∀ x, Legal (system j x)) ∧ (∀ x, Legal (system (j+1) x)) from
    (this k).1 mode
  intro j
  induction j with
  | zero =>
    constructor
    · simp [Legal,system]
    · intro x b h
      cases x <;> simp [system] at h
      · rcases h with rfl | rfl <;> constructor
      · subst b; constructor
  | succ j ih =>
    refine ⟨ih.2,?_⟩
    intro x b h
    rw [system] at h
    have l : Legal (system (j+1) .real ++ system j .pair) := by
      intro v hv
      rcases List.mem_append.mp hv with h | h
      · exact ih.2 _ v h
      · exact ih.1 _ v h
    rcases List.mem_append.mp h with h | h
    · rcases List.mem_append.mp h with h | h
      · exact l b h
      · split at h
        · simp at h
        · exact l b h
    · exact boundaryLegal (j+4) (by omega) x b h

theorem scheduleFeasible (k : Nat) (mode : Kind) (role : Nat → Role) (rows : List Equation)
    (layout : ∀ e ∈ rows, ∃ n, (n,classify role e) ∈ system k mode) :
    ∃ q : Nat → Nat, (∀ j, q j < 2) ∧ ∀ e ∈ rows, Meets q e := by
  apply simultaneous role rows
  intro e he
  obtain ⟨n,hn⟩ := layout e he
  exact allDepths k mode _ hn

#print axioms scheduleFeasible
end ReflectFFT.Ports
