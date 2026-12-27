import Rotation
import Recursive

/- Wires are scalar functions on the entire input space I. Constants
   cannot inspect the input. A context is the set of available wires. -/
namespace FmaFFT.Circuit
open Lean.Grind Rotation
variable {R I : Type} [CommRing R]
abbrev W (I R : Type) := I → R
abbrev Ctx (I R : Type) := W I R → Prop

class Scalars (R : Type) [CommRing R] where
  ok : R → Prop
  one : ok 1
  neg {x} : ok x → ok (-x)
  mul {x y} : ok x → ok y → ok (x*y)
  add {x y} : ok x → ok y → ok (x+y)

variable [Scalars R]
open Scalars
def Inc (A B : Ctx I R) := ∀ ⦃u⦄, A u → B u
def join (A B : Ctx I R) : Ctx I R := fun u => A u ∨ B u
def ins (A : Ctx I R) (w : W I R) : Ctx I R := fun u => A u ∨ u = w

inductive Run (A : Ctx I R) : Nat → Ctx I R → Prop
| nil : Run A 0 A
| snoc {n B x y} (r : Run A n B) (hx : B x) (hy : B y) (pos : Bool)
    (c : R) (hc : ok c) : Run A (n+1) (ins B (fun i => c*y i + sign pos*x i))

variable {A B C : Ctx I R} {m n : Nat}
theorem Run.inc (r : Run A n B) : Inc A B := by
  induction r with
  | nil => exact fun _ h => h
  | snoc _ _ _ _ _ _ ih => exact fun _ h => Or.inl (ih h)

theorem Run.seq (r : Run A m B) (s : Run B n C) : Run A (m+n) C := by
  induction s with
  | nil => exact r
  | snoc _ x y p c h ih => exact ih.snoc x y p c h

theorem Run.lift (r : Run A n B) (h : Inc A C) :
    ∃ D, Run C n D ∧ Inc B D := by
  induction r with
  | nil => exact ⟨_, .nil, h⟩
  | snoc _ x y p c hc ih =>
    obtain ⟨_,r',l⟩ := ih
    refine ⟨_,r'.snoc (l x) (l y) p c hc, ?_⟩
    exact fun _ v => Or.imp (fun a => l a) id v

theorem Run.both (r : Run A m B) (s : Run A n C) :
    ∃ D, Run A (m+n) D ∧ Inc B D ∧ Inc C D := by
  obtain ⟨_,q,l⟩ := s.lift r.inc
  exact ⟨_,r.seq q,q.inc,l⟩

theorem batch (P : Nat → Ctx I R → Prop)
    (mono : ∀ j B C, Inc B C → P j B → P j C)
    (build : ∀ j, j < m → ∃ B, Run A n B ∧ P j B) :
    ∃ B, Run A (m*n) B ∧ ∀ j, j < m → P j B := by
  induction m with
  | zero => exact ⟨_, Nat.zero_mul n ▸ Run.nil, by simp⟩
  | succ m ih =>
    obtain ⟨_,a,ha⟩ := ih (fun j h => build j (by omega))
    obtain ⟨_,b,hb⟩ := build m (by omega)
    obtain ⟨_,r,u,v⟩ := a.both b
    rw [Nat.succ_mul]
    refine ⟨_,r, fun j hj => ?_⟩
    by_cases e : j = m
    · subst j; exact mono m _ _ v hb
    · exact mono j _ _ u (ha j (by omega))

theorem emit {x y : W I R} {c : R} (hx : A x) (hy : A y)
    (p : Bool) (hc : ok c) (z : W I R)
    (hz : ∀ i, z i = c*y i + sign p*x i) :
    ∃ B, Run A 1 B ∧ B z := by
  refine ⟨_,Run.nil.snoc hx hy p c hc, Or.inr (funext hz)⟩

def Sc (A : Ctx I R) (v : W I R) : Prop :=
  ∃ (x : W I R) (c : R), A x ∧ ok c ∧ ∀ i, v i = c*x i

theorem Sc.up {v : W I R} (h : Sc A v) (l : Inc A B) : Sc B v := by
  obtain ⟨x,c,a,b,e⟩ := h
  exact ⟨x,c,l a,b,e⟩

theorem plain {v : W I R} (h : A v) : Sc A v :=
  ⟨v,1,h,one,by intro i; grind⟩

theorem Sc.flip {v : W I R} (h : Sc A v) : Sc A (fun i => -v i) := by
  obtain ⟨x,c,a,b,e⟩ := h
  exact ⟨x,-c,a,neg b,by intro i; dsimp; rw [e]; grind⟩

theorem gate {u v : W I R} {c : R} (a : A u) (b : Sc A v) (hc : ok c) :
    ∃ B, Run A 1 B ∧ B (fun i => u i + c*v i) := by
  obtain ⟨x,d,h,g,e⟩ := b
  apply emit a h true (mul hc g)
  intro i; rw [e]; simp only [sign, ↓reduceIte]; grind

theorem pm {u v : W I R} (a : A u) (b : Sc A v) :
    ∃ B, Run A 2 B ∧ B (fun i => u i + v i) ∧ B (fun i => u i - v i) := by
  obtain ⟨_,r,h⟩ := gate a b one
  obtain ⟨_,s,g⟩ := gate a b (neg one)
  obtain ⟨_,t,l,k⟩ := r.both s
  refine ⟨_,t,?_,?_⟩
  · rw [show (fun i => u i + v i) = (fun i => u i + 1*v i) by funext; grind]; exact l h
  · rw [show (fun i => u i - v i) = (fun i => u i + -1*v i) by funext; grind]; exact k g

theorem two : ok (2:R) := by
  rw [show (2:R) = 1+1 by grind]
  exact add one one

structure Axis (A : Ctx I R) where
  u : W I R
  v : W I R
  hu : A u
  hv : Sc A v

def Axis.lo (a : Axis A) : W I R := fun j => a.u j + a.v j
def Axis.hi (a : Axis A) : W I R := fun j => a.u j - a.v j
def Axis.up (a : Axis A) (l : Inc A B) : Axis B := ⟨a.u,a.v,l a.hu,a.hv.up l⟩

theorem share (d g : Axis A) :
    ∃ B, Run A 5 B ∧ B d.lo ∧ B g.hi ∧
      B (fun i => d.lo i + g.lo i) ∧ B (fun i => d.hi i + g.hi i) := by
  obtain ⟨_,a,hd⟩ := gate d.hu d.hv one
  obtain ⟨_,b,hg⟩ := gate g.hu g.hv (neg one)
  rw [show (fun i => d.u i + 1*d.v i) = d.lo by funext; unfold Axis.lo; grind] at hd
  rw [show (fun i => g.u i + -1*g.v i) = g.hi by funext; unfold Axis.hi; grind] at hg
  obtain ⟨_,r,l,k⟩ := a.both b
  obtain ⟨_,s,hs⟩ := gate (l hd) (plain (k hg)) one
  have u := r.seq s
  obtain ⟨_,p,hp⟩ := gate hs (g.hv.up u.inc) two
  obtain ⟨_,q,hq⟩ := gate hs (d.hv.up u.inc) (neg two)
  obtain ⟨_,t,j,m'⟩ := p.both q
  refine ⟨_,u.seq t,t.inc (s.inc (l hd)),t.inc (s.inc (k hg)),?_,?_⟩
  · rw [show (fun i => d.lo i + g.lo i) = (fun i => d.lo i + 1*g.hi i + 2*g.v i)
          by funext; unfold Axis.lo Axis.hi; grind]
    exact j hp
  · rw [show (fun i => d.hi i + g.hi i) = (fun i => d.lo i + 1*g.hi i + -2*d.v i)
          by funext; unfold Axis.lo Axis.hi; grind]
    exact m' hq

def Have (A : Ctx I R) (i : R) (z : W I R) :=
  ∃ a b, A a ∧ A b ∧ ∀ j, z j = a j + i*b j

def Ready (A : Ctx I R) (i : R) (z w : W I R) :=
  ∃ a b : Axis A, (∀ j, z j = a.lo j + i*b.lo j) ∧ (∀ j, w j = a.hi j + i*b.hi j)

def Scaled (A : Ctx I R) (i : R) (z : W I R) :=
  ∃ a b : W I R, Sc A a ∧ Sc A b ∧ ∀ j, z j = a j + i*b j

variable {i : R} {z w : W I R}
omit [Scalars R] in
theorem Have.up (h : Have A i z) (l : Inc A B) : Have B i z := by
  obtain ⟨a,b,u,v,e⟩ := h
  exact ⟨a,b,l u,l v,e⟩

theorem Ready.up (h : Ready A i z w) (l : Inc A B) : Ready B i z w := by
  obtain ⟨a,b,u,v⟩ := h
  exact ⟨a.up l,b.up l,u,v⟩

theorem Scaled.up (h : Scaled A i z) (l : Inc A B) : Scaled B i z := by
  obtain ⟨a,b,u,v,e⟩ := h
  exact ⟨a,b,u.up l,v.up l,e⟩

theorem Have.scale (h : Have A i z) : Scaled A i z := by
  obtain ⟨a,b,u,v,e⟩ := h
  exact ⟨a,b,plain u,plain v,e⟩

theorem butterfly {x y : W I R} (u : Have A i x) (v : Scaled A i y)
    (p : ∀ j, z j = x j + y j) (q : ∀ j, w j = x j - y j) : Ready A i z w := by
  obtain ⟨a,b,h,k,e⟩ := u
  obtain ⟨c,d,f,g,l⟩ := v
  refine ⟨⟨a,c,h,f⟩,⟨b,d,k,g⟩,?_,?_⟩
  · intro j; rw [p,e,l]; simp only [Axis.lo]; grind
  · intro j; rw [q,e,l]; simp only [Axis.hi]; grind

theorem finish (h : Ready A i z w) : ∃ B, Run A 4 B ∧ Have B i z ∧ Have B i w := by
  obtain ⟨a,b,u,v⟩ := h
  obtain ⟨_,p,g,j⟩ := pm a.hu a.hv
  obtain ⟨_,q,k,l⟩ := pm b.hu b.hv
  obtain ⟨_,r,c,d⟩ := p.both q
  exact ⟨_,r,⟨a.lo,b.lo,c g,d k,u⟩,⟨a.hi,b.hi,c j,d l,v⟩⟩

#print axioms share
end FmaFFT.Circuit
