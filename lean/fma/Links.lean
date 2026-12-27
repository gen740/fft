import Pruned

namespace ReflectFFT.Links
open Lean.Grind FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {I R : Type} [CommRing R] [Scalars R]

-- The second output is signed so that the available correction is always
-- the first component. The next layer may route either port to any pair.
structure Port (I R : Type) where
  a : W I R
  b : W I R

def keep (p : Port I R) := fun j => p.a j + p.b j
def omitWire (p : Port I R) := fun j => p.a j - p.b j

def Live (A : Ctx I R) (p : Port I R) := A (keep p) ∧ Sc A p.a
def left (p q : Port I R) (c : R) : Port I R :=
  ⟨keep p,fun j => c*omitWire q j⟩
def right (p q : Port I R) (c : R) : Port I R :=
  ⟨fun j => c*keep q j,omitWire p⟩

variable {A B : Ctx I R}
theorem Live.up {p : Port I R} (h : Live A p) (l : Inc A B) : Live B p :=
  ⟨l h.1,h.2.up l⟩

theorem advance {p q : Port I R} {c : R} (u : Live A p) (v : Live A q) (hc : ok c) :
    ∃ B, Run A 3 B ∧ Live B (left p q c) ∧ Live B (right p q c) := by
  have hq : Sc A (fun j => q.a j - -q.b j) := by
    rw [show (fun j => q.a j - -q.b j) = keep q by funext; unfold keep; grind]
    exact plain v.1
  obtain ⟨B,r,h,k⟩ := linked (a:=p.a) (b:=p.b) u.1 hq (.inl ⟨u.2,v.2⟩) hc
  refine ⟨B,r,⟨?_,plain (r.inc u.1)⟩,⟨?_,_,c,r.inc v.1,hc,fun _ => rfl⟩⟩
  · refine Eq.mpr (congrArg B ?_) h; funext; simp only [keep,left,omitWire]; grind
  · refine Eq.mpr (congrArg B ?_) k; funext; simp only [keep,right,omitWire]; grind

abbrev Bank (I R : Type) := Nat → Bool → Port I R
def ReadyBank (A : Ctx I R) (n : Nat) (f : Bank I R) :=
  ∀ j, j < n → ∀ b, Live A (f j b)

-- A stage reads only indices below n. Fan-out and permutations are free.
structure Step (R : Type) (n : Nat) [CommRing R] [Scalars R] where
  src : Nat → Bool → Nat
  side : Nat → Bool → Bool
  bound : ∀ j, j < n → ∀ b, src j b < n
  factor : Nat → R
  legal : ∀ j, j < n → ok (factor j)

variable {n : Nat}
def applyStep (s : Step R n) (f : Bank I R) : Bank I R := fun j b =>
  let read := fun k => f (s.src j k) (s.side j k)
  (if b then right else left) (read false) (read true) (s.factor j)

def route (f : Bank I R) : List (Step R n) → Bank I R
  | [] => f
  | s::ss => route (applyStep s f) ss

theorem routeLive (ss : List (Step R n)) (f : Bank I R) (h : ReadyBank A n f) :
    ∃ B, Run A (ss.length*(n*3)) B ∧ ReadyBank B n (route f ss) := by
  induction ss generalizing A f with
  | nil => simp only [List.length_nil,Nat.zero_mul,route]; exact ⟨_,.nil,h⟩
  | cons s ss ih =>
    have step : ∃ B, Run A (n*3) B ∧ ReadyBank B n (applyStep s f) := by
      apply batch (fun j B => ∀ b, Live B (applyStep s f j b))
      · exact fun _ _ _ l h b => (h b).up l
      · intro j hj
        obtain ⟨B,r,u,v⟩ := advance (h _ (s.bound j hj false) (s.side j false))
          (h _ (s.bound j hj true) (s.side j true)) (s.legal j hj)
        exact ⟨_,r,fun b => by cases b; exact u; exact v⟩
    obtain ⟨_,r,g⟩ := step
    obtain ⟨_,p,k⟩ := ih _ g
    rw [List.length_cons,Nat.succ_mul,Nat.add_comm]
    exact ⟨_,r.seq p,k⟩

theorem finish (ss : List (Step R n)) (f : Bank I R) (h : ReadyBank A n f) :
    ∃ B, Run A (ss.length*(n*3)+n*2) B ∧
      ∀ j, j < n → ∀ b, B (keep (route f ss j b)) ∧ B (omitWire (route f ss j b)) := by
  obtain ⟨C,r,k⟩ := routeLive ss f h
  have close (p : Port I R) (hp : Live C p) : ∃ B, Run C 1 B ∧ B (omitWire p) := by
    obtain ⟨x,c,hx,hc,e⟩ := hp.2
    apply emit hp.1 hx false (mul two hc)
    intro i; simp only [keep,omitWire,FmaFFT.Rotation.sign]; rw [e]; grind
  have last : ∃ B, Run C (n*2) B ∧ ∀ j, j < n → ∀ b, B (omitWire (route f ss j b)) := by
    apply batch (fun j B => ∀ b, B (omitWire (route f ss j b)))
    · exact fun _ _ _ l h b => l (h b)
    · intro j hj
      obtain ⟨_,a,u⟩ := close _ (k j hj false)
      obtain ⟨_,b,v⟩ := close _ (k j hj true)
      obtain ⟨_,t,l,m⟩ := a.both b
      exact ⟨_,t,fun b => by cases b; exact l u; exact m v⟩
  obtain ⟨_,t,z⟩ := last
  exact ⟨_,r.seq t,fun j hj b => ⟨t.inc (k j hj b).1,z j hj b⟩⟩

#print axioms finish

-- Start from the individual operands. Cost includes both ends.
theorem network (ss : List (Step R n)) (f : Bank I R)
    (inputs : ∀ j, j < n → ∀ b, A (f j b).a ∧ Sc A (f j b).b) :
    ∃ B, Run A ((3*ss.length+4)*n) B ∧
      ∀ j, j < n → ∀ b, B (keep (route f ss j b)) ∧ B (omitWire (route f ss j b)) := by
  have openPort (p : Port I R) (hp : A p.a ∧ Sc A p.b) :
      ∃ B, Run A 1 B ∧ Live B p := by
    obtain ⟨_,r,k⟩ := gate hp.1 hp.2 one
    refine ⟨_,r,?_,plain (r.inc hp.1)⟩
    rw [show keep p = (fun j => p.a j + 1*p.b j) by funext; unfold keep; grind]
    exact k
  have start : ∃ B, Run A (n*2) B ∧ ReadyBank B n f := by
    apply batch (fun j B => ∀ b, Live B (f j b))
    · exact fun _ _ _ l h b => (h b).up l
    · intro j hj
      obtain ⟨_,a,u⟩ := openPort _ (inputs j hj false)
      obtain ⟨_,b,v⟩ := openPort _ (inputs j hj true)
      obtain ⟨_,t,l,m⟩ := a.both b
      exact ⟨_,t,fun b => by cases b; exact u.up l; exact v.up m⟩
  obtain ⟨_,r,k⟩ := start
  obtain ⟨_,p,z⟩ := finish ss f k
  rw [show (3*ss.length+4)*n = n*2+(ss.length*(n*3)+n*2) by grind]
  exact ⟨_,r.seq p,z⟩

#print axioms network
end ReflectFFT.Links
