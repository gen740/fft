import Pruned

/-! ## Available wires and composition -/

namespace ReflectFFT.Full
open Lean.Grind FmaFFT FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {I R : Type} [CommRing R] [Scalars R] {A B C : Ctx I R}
variable {a b c d x y z w : W I R} {t s : R} {m n : Nat}

def plus (a b : W I R) := fun j => a j+b j
def sub (a b : W I R) := fun j => a j-b j
def minus (a : W I R) := fun j => -a j
def scale (c : R) (a : W I R) := fun j => c*a j
scoped infixl:65 " ⊞ " => plus
scoped infixl:65 " ⊟ " => sub
scoped infixr:70 " ⋆ " => scale
scoped prefix:75 " ∼ " => minus
macro "wire_eq" : tactic => `(tactic| (funext j; simp only [plus,sub,minus,scale]; grind))

def H (A : Ctx I R) (u : W I R) := A u ∨ A (∼u)
omit [Scalars R] in
theorem H.up (h : H A x) (l : Inc A B) : H B x := Or.imp (fun u => l u) (fun u => l u) h
omit [Scalars R] in
theorem H.flip (h : H A x) : H A (∼x) := by
  unfold H; rw [show ∼(∼x) = x by wire_eq]; exact h.symm
theorem H.sc (h : H A x) : Sc A x := by
  rcases h with h|h
  · exact plain h
  · exact ⟨_,-1,h,neg one,by intro j; unfold minus; grind⟩
theorem times (ht : ok t) (h : Sc A x) : Sc A (t ⋆ x) := by
  obtain ⟨v,g,e,hg,f⟩ := h
  exact ⟨v,t*g,e,mul ht hg,by intro j; unfold scale; rw [f]; grind⟩

-- P holds in every extension of the actual result context. This lets later
-- gates read results from independent branches without reissuing the gates.
def Build (A : Ctx I R) (n : Nat) (P : Ctx I R → Prop) :=
  ∃ B, Run A n B ∧ ∀ ⦃C⦄, Inc B C → P C
variable {P Q : Ctx I R → Prop}
theorem Build.seq (r : Build A m P)
    (g : ∀ B, Inc A B → P B → Build B n Q) : Build A (m+n) Q := by
  obtain ⟨B,h,p⟩ := r
  obtain ⟨_,k,l⟩ := g B h.inc (p (fun _ x => x))
  exact ⟨_,h.seq k,l⟩
theorem Build.map (r : Build A m P)
    (g : ∀ B, Inc A B → P B → Q B) : Build A m Q := by
  obtain ⟨B,h,p⟩ := r
  exact ⟨B,h,fun _ l => g _ (fun _ x => l (h.inc x)) (p l)⟩
theorem Build.both (r : Build A m P) (s : Build A n Q) :
    Build A (m+n) (fun B => P B ∧ Q B) := by
  obtain ⟨_,h,p⟩ := r
  obtain ⟨_,k,q⟩ := s
  obtain ⟨_,l,u,v⟩ := h.both k
  exact ⟨_,l,fun _ i => ⟨p (fun _ x => i (u x)),q (fun _ x => i (v x))⟩⟩
theorem bundle (P : Nat → Ctx I R → Prop)
    (g : ∀ j, j < m → Build A n (P j)) :
    Build A (m*n) (fun B => ∀ j, j < m → P j B) := by
  induction m with
  | zero => exact ⟨_,by rw [Nat.zero_mul]; exact .nil,by simp⟩
  | succ m ih =>
    rw [Nat.succ_mul]
    apply ((ih (fun j h => g j (by omega))).both (g m (by omega))).map
    intro B _ p j hj
    by_cases e : j=m
    · subst j; exact p.2
    exact p.1 j (by omega)
theorem addG (h : H A x) (g : Sc A y) : Build A 1 (fun B => B (x ⊞ y)) := by
  obtain ⟨v,k,e,hk,f⟩ := g
  suffices ∃ B, Run A 1 B ∧ B (x ⊞ y) by
    obtain ⟨_,r,u⟩ := this; exact ⟨_,r,fun _ i => i u⟩
  rcases h with h|h
  · apply emit h e true hk; intro j; unfold plus; rw [f]; simp only [Rotation.sign]; grind
  · apply emit h e false hk; intro j; unfold plus minus; rw [f]; simp only [Rotation.sign]; grind
theorem subG (h : H A x) (g : Sc A y) : Build A 1 (fun B => B (x ⊟ y)) := by
  rw [show x ⊟ y = x ⊞ ∼y by wire_eq]; exact addG h g.flip
def Pair (A : Ctx I R) (a b : W I R) := A (a ⊞ b) ∧ A (a ⊟ b)
theorem pmG (h : H A x) (g : Sc A y) : Build A 2 (fun B => Pair B x y) :=
  (addG h g).both (subG h g)

-- Two sides of an unfinished output butterfly.
def Axis (A : Ctx I R) (u v : W I R) :=
  ∃ a b, H A a ∧ Sc A b ∧ u = a ⊞ b ∧ v = a ⊟ b
theorem Axis.up (h : Axis A x y) (l : Inc A B) : Axis B x y := by
  obtain ⟨a,b,h,g,rfl,rfl⟩ := h; exact ⟨_,_,h.up l,g.up l,rfl,rfl⟩
theorem Axis.flip (h : Axis A x y) : Axis A (∼x) (∼y) := by
  obtain ⟨a,b,h,g,rfl,rfl⟩ := h; exact ⟨_,_,h.flip,g.flip,by wire_eq,by wire_eq⟩
theorem Axis.close (h : Axis A x y) : Build A 2 (fun B => B x ∧ B y) := by
  obtain ⟨a,b,h,g,rfl,rfl⟩ := h; exact pmG h g

-- One retained side, plus a correction. f=true means centre, false means tail.
def Half (A : Ctx I R) (f : Bool) (p q : W I R) :=
  H A p ∧ Sc A (if f then p ⊞ q else p ⊟ q)
variable {f : Bool}
theorem Half.up (h : Half A f x y) (l : Inc A B) : Half B f x y :=
  ⟨h.1.up l,h.2.up l⟩
theorem Half.negate (h : Half A f x y) : Half A f (∼x) (∼y) := by
  refine ⟨h.1.flip,?_⟩
  rw [show (if f then ∼x ⊞ ∼y else ∼x ⊟ ∼y) = ∼(if f then x ⊞ y else x ⊟ y) by
    cases f <;> simp <;> wire_eq]
  exact h.2.flip
theorem Half.close (h : Half A f x y) : Build A 1 (fun B => B y) := by
  cases f
  · rw [show y = x ⊟ (x ⊟ y) by wire_eq]; exact subG h.1 h.2
  · rw [show y = ∼x ⊞ (x ⊞ y) by wire_eq]; exact addG h.1.flip h.2
theorem Axis.openLo (h : Axis A x y) (f : Bool) :
    Build A 1 (fun B => Half B f x y) := by
  obtain ⟨a,b,h,g,rfl,rfl⟩ := h
  apply (addG h g).map
  intro B l p
  refine ⟨.inl p,?_⟩
  cases f
  · rw [ite_eq_right (by decide : ¬ false = true),show a ⊞ b ⊟ (a ⊟ b) = (2:R) ⋆ b by wire_eq]
    exact times two (g.up l)
  · rw [ite_eq_left rfl,show a ⊞ b ⊞ (a ⊟ b) = (2:R) ⋆ a by wire_eq]
    exact times two (h.sc.up l)
theorem Axis.rev (h : Axis A x y) : Axis A y x := by
  obtain ⟨a,b,h,g,rfl,rfl⟩ := h; exact ⟨_,_,h,g.flip,by wire_eq,by wire_eq⟩

-- Opposite sides. The same three gates work for either correction type.
theorem link (u : Half A f a b) (v : Half A f d c) (ht : ok t) :
    Build A 3 (fun B => B (a ⊞ t ⋆ c) ∧ B (b ⊞ t ⋆ d)) := by
  cases f
  · apply (addG u.1 (times ht v.1.sc)).seq (n:=2)
    intro B l h
    have p := subG (.inl h) (times ht (v.2.up l))
    have q := subG (.inl h) (u.2.up l)
    simp only [Bool.false_eq_true,↓reduceIte] at p q
    rw [show a ⊞ t ⋆ d ⊟ t ⋆ (d ⊟ c) = a ⊞ t ⋆ c by wire_eq] at p
    rw [show a ⊞ t ⋆ d ⊟ (a ⊟ b) = b ⊞ t ⋆ d by wire_eq] at q
    exact p.both q
  · apply (subG u.1 (times ht v.1.sc)).seq (n:=2)
    intro B l h
    have p := addG (.inl h) (times ht (v.2.up l))
    have q := addG (H.flip (.inl h)) (u.2.up l)
    simp only [↓reduceIte] at p q
    rw [show a ⊟ t ⋆ d ⊞ t ⋆ (d ⊞ c) = a ⊞ t ⋆ c by wire_eq] at p
    rw [show ∼(a ⊟ t ⋆ d) ⊞ (a ⊞ b) = b ⊞ t ⋆ d by wire_eq] at q
    exact p.both q

#print axioms link
end ReflectFFT.Full

/-! ## Two frequency pairs -/

namespace ReflectFFT.Full
open Lean.Grind FmaFFT FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {I R : Type} [CommRing R] [Scalars R] {A B C : Ctx I R}
variable {a b c d x y z w : W I R} {t s : R} {m n : Nat}

variable {f : Bool}
def Pos (A : Ctx I R) (f : Bool) (a b : W I R) :=
  A (a ⊞ b) ∧ Sc A (if f then a else b)
def Neg (A : Ctx I R) (f : Bool) (x y : W I R) :=
  Sc A (x ⊟ y) ∧ Sc A (if f then x else y)
theorem Pos.up (h : Pos A f a b) (l : Inc A B) : Pos B f a b :=
  ⟨l h.1,h.2.up l⟩
theorem Neg.up (h : Neg A f x y) (l : Inc A B) : Neg B f x y :=
  ⟨h.1.up l,h.2.up l⟩
theorem Neg.rev (h : Neg A f x y) : Neg A (!f) y x := by
  rw [Neg,show y ⊟ x = ∼(x ⊟ y) by wire_eq]
  exact ⟨h.1.flip,by cases f <;> exact h.2⟩

def Twin (A : Ctx I R) (a b x y : W I R) :=
  Pair A (a ⊞ b) (x ⊞ y) ∧ Pair A (a ⊟ b) (x ⊟ y)

theorem finish (u : Pos A f a b) (v : Neg A f x y) :
    Build A 5 (fun B => Twin B a b x y) := by
  have l : (Sc A a ∧ Sc A x) ∨ (Sc A b ∧ Sc A y) := by
    cases f
    · exact .inr ⟨u.2,v.2⟩
    · exact .inl ⟨u.2,v.2⟩
  obtain ⟨_,r,k,g,h,j⟩ := closeLink (a:=a) (b:=b) (x:=x) (y:=y) u.1 v.1 l one
  simp only [Semiring.one_mul] at k g h j
  exact ⟨_,r,fun _ i => ⟨⟨i k,i h⟩,⟨i g,i j⟩⟩⟩

theorem link1 (u : Half A f a b) (v : Half A f d c) :
    Build A 3 (fun B => B (a ⊞ c) ∧ B (b ⊞ d)) := by
  have h := link u v one
  rw [show (1:R) ⋆ c = c by wire_eq, show (1:R) ⋆ d = d by wire_eq] at h
  exact h
theorem link2 (u : Half A f a b) (v : Half A f d c) :
    Build A 3 (fun B => B (a ⊟ c) ∧ B (b ⊟ d)) := by
  have h := link u v (neg one)
  rw [show a ⊞ (-1:R) ⋆ c = a ⊟ c by wire_eq, show b ⊞ (-1:R) ⋆ d = b ⊟ d by wire_eq] at h
  exact h

theorem evenPair (u : Axis A a b) (v : Axis A c d) (f : Bool) :
    Build A 5 (fun B => Pos B f a c ∧ Pos B (!f) b d) := by
  cases f
  · apply ((u.rev.openLo true).both (v.openLo true)).seq (n:=3)
    intro B _ h
    apply (link1 h.2 h.1).map
    intro C l k
    rw [show c ⊞ a = a ⊞ c by wire_eq,show d ⊞ b = b ⊞ d by wire_eq] at k
    exact ⟨⟨k.1,h.2.1.sc.up l⟩,⟨k.2,h.1.1.sc.up l⟩⟩
  · apply ((u.openLo true).both (v.rev.openLo true)).seq (n:=3)
    intro B _ h
    apply (link1 h.1 h.2).map
    intro C l k
    exact ⟨⟨k.1,h.1.1.sc.up l⟩,⟨k.2,h.2.1.sc.up l⟩⟩

structure Angle (R : Type) [CommRing R] [Scalars R] where
  h : R
  t : R
  s : R
  hh : ok h
  ht : ok t
  hs : ok s
  inv : s*t=1

variable (g : Angle R)
def p (x y : W I R) := x ⊞ g.t ⋆ y
def q (x y : W I R) := y ⊟ g.t ⋆ x
def rotP (x y : W I R) := g.h ⋆ p g x y
def rotQ (x y : W I R) := g.h ⋆ q g x y

-- The first copy supplied P, the second supplied Q.
theorem oddXY (l : A (p g x y)) (r : A (q g z w))
    (live : (Sc A x ∧ Sc A z) ∨ (Sc A y ∧ Sc A w)) :
    Build A 3 (fun B => Neg B true (rotP g x y) (rotP g z w) ∧
      Neg B false (rotQ g x y) (rotQ g z w)) := by
  obtain ⟨_,u,v,k⟩ := pruned (x:=x) (y:=y) (z:=z) (w:=w) l r live g.ht g.hs g.inv false
  refine ⟨_,u,?_⟩
  intro B i
  have h := fun {x} (e : A x) => i (u.inc e)
  refine ⟨⟨?_,times g.hh (plain (h l))⟩,⟨?_,times g.hh (plain (h r))⟩⟩
  · rw [show rotP g x y ⊟ rotP g z w = g.h ⋆ leftOut (Rotation.sign false) g.t x y z w by
          funext; simp only [rotP,p,scale,plus,sub,leftOut,Rotation.sign]; grind]
    exact times g.hh (plain (i v))
  · rw [show rotQ g x y ⊟ rotQ g z w = g.h ⋆ rightOut (Rotation.sign false) g.t x y z w by
          funext; simp only [rotQ,q,scale,sub,rightOut,Rotation.sign]; grind]
    exact times g.hh (k.up i)

def Row (A : Ctx I R) (a b c d x y z w : W I R) :=
  Twin A a c (rotP g x y) (rotP g z w) ∧ Twin A b d (rotQ g x y) (rotQ g z w)

theorem row (u : Axis A a b) (v : Axis A c d)
    (l : A (if f then p g x y else q g x y)) (r : A (if f then q g z w else p g z w))
    (live : (Sc A x ∧ Sc A z) ∨ (Sc A y ∧ Sc A w)) :
    Build A 18 (fun B => Row g B a b c d x y z w) := by
  have odd : Build A 3 (fun B => Neg B f (rotP g x y) (rotP g z w) ∧
      Neg B (!f) (rotQ g x y) (rotQ g z w)) := by
    cases f
    · apply (oddXY g (x:=z) (y:=w) (z:=x) (w:=y) r l (by rcases live with h|h; exact .inl h.symm; exact .inr h.symm)).map
      exact fun _ _ h => ⟨Neg.rev h.1,Neg.rev h.2⟩
    · exact oddXY g l r live
  apply ((evenPair u v f).both odd).seq (n:=10)
  exact fun _ _ h => (finish h.1.1 h.2.1).both (finish h.1.2 h.2.2)

#print axioms row
end ReflectFFT.Full

/-! ## Quarter-frequency correction -/

namespace ReflectFFT.Full
open Lean.Grind FmaFFT FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {I R : Type} [CommRing R] [Scalars R] {A B C : Ctx I R}
variable {a b c d x y z w : W I R} {t s : R} {m n : Nat}

-- At the quarter frequency e=0 leaves two wires implicit. The paired
-- eight-point base is the exception (e=1).
structure Odd (I R : Type) where
  x : W I R
  y : W I R
  z : W I R
  w : W I R

-- x=Re sum, y=−Im difference, z=Im sum, w=Re difference.
def Stored (A : Ctx I R) (e : Nat) (o : Odd I R) :=
  H A o.w ∧ H A o.y ∧
    ((e=1 ∧ H A o.x ∧ H A o.z) ∨
     (e=0 ∧ ∃ f, Half A f o.w o.x ∧ Half A f (∼o.y) o.z))

variable {f : Bool} {o : Odd I R} {e : Nat}
theorem Stored.up (h : Stored A e o) (l : Inc A B) : Stored B e o := by
  refine ⟨h.1.up l,h.2.1.up l,?_⟩
  rcases h.2.2 with ⟨r,g,k⟩|⟨r,i,g,k⟩
  · exact .inl ⟨r,g.up l,k.up l⟩
  exact .inr ⟨r,i,g.up l,k.up l⟩

theorem linkN (u : Half A f a b) (v : Half A f d c) (ht : ok t) :
    Build A 3 (fun B => B (∼(a ⊞ t ⋆ c)) ∧ B (b ⊞ t ⋆ d)) := by
  cases f
  · apply (addG u.1 (times ht v.1.sc)).seq (n:=2)
    intro B l h
    have p := addG (H.flip (.inl h)) (times ht (v.2.up l))
    have q := subG (.inl h) (u.2.up l)
    simp only [Bool.false_eq_true,↓reduceIte] at p q
    rw [show ∼(a ⊞ t ⋆ d) ⊞ t ⋆ (d ⊟ c) = ∼(a ⊞ t ⋆ c) by wire_eq] at p
    rw [show a ⊞ t ⋆ d ⊟ (a ⊟ b) = b ⊞ t ⋆ d by wire_eq] at q
    exact p.both q
  · apply (subG u.1 (times ht v.1.sc)).seq (n:=2)
    intro B l h
    have p := subG (H.flip (.inl h)) (times ht (v.2.up l))
    have q := addG (H.flip (.inl h)) (u.2.up l)
    simp only [↓reduceIte] at p q
    rw [show ∼(a ⊟ t ⋆ d) ⊟ t ⋆ (d ⊞ c) = ∼(a ⊞ t ⋆ c) by wire_eq] at p
    rw [show ∼(a ⊟ t ⋆ d) ⊞ (a ⊞ b) = b ⊞ t ⋆ d by wire_eq] at q
    exact p.both q

variable (g : Angle R)
def Chosen (A : Ctx I R) (f : Bool) (o : Odd I R) :=
  A (if f then p g o.x o.y else q g o.x o.y) ∧
  A (if f then q g o.z o.w else p g o.z o.w) ∧ Sc A o.y ∧ Sc A o.w

theorem choose (h : Stored A e o) (f : Bool) :
    Build A (3-e) (fun B => Chosen g B f o) := by
  obtain ⟨hw,hy,h⟩ := h
  have extra : Build A (3-e) (fun B => B (if f then p g o.x o.y else q g o.x o.y) ∧
      B (if f then q g o.z o.w else p g o.z o.w)) := by
    rcases h with ⟨rfl,hx,hz⟩|⟨rfl,i,u,v⟩
    · cases f
      · exact (subG hy (times g.ht hx.sc)).both (addG hz (times g.ht hw.sc))
      · exact (addG hx (times g.ht hy.sc)).both (subG hw (times g.ht hz.sc))
    cases f
    · have k := linkN v u g.ht
      rw [show ∼(∼o.y ⊞ g.t ⋆ o.x) = q g o.x o.y by unfold q; wire_eq] at k
      exact k
    · have k := link u v (neg g.ht)
      rw [show o.w ⊞ -g.t ⋆ o.z = q g o.z o.w by unfold q; wire_eq,
          show o.x ⊞ -g.t ⋆ ∼o.y = p g o.x o.y by unfold p; wire_eq] at k
      exact k.map (fun _ _ h => h.symm)
  exact extra.map (fun _ l k => ⟨k.1,k.2,hy.sc.up l,hw.sc.up l⟩)

theorem restoreQ (hp : A (p g x y)) (hy : Sc A y) :
    Build A 1 (fun B => Sc B (rotQ g x y)) := by
  apply (addG (H.flip (.inl hp)) (times (add g.ht g.hs) hy)).map
  intro B _ k
  refine ⟨_,g.h*g.t,k,mul g.hh g.ht,?_⟩
  intro j; simp only [rotQ,q,plus,minus,p,sub,scale]
  have := g.inv
  grind
theorem restoreP (hq : A (q g z w)) (hw : Sc A w) :
    Build A 1 (fun B => Sc B (rotP g z w)) := by
  apply (addG (H.flip (.inl hq)) (times (add one (mul g.ht g.ht)) hw)).map
  intro B _ k
  refine ⟨_,g.h*g.s,k,mul g.hh g.hs,?_⟩
  intro j; simp only [rotP,q,plus,minus,p,sub,scale]
  have := g.inv
  grind

theorem realTurn (h : Stored A e o) (he : e ≤ 1) :
    Build A (5-e) (fun B =>
      Sc B (rotP g o.x o.y) ∧ Sc B (rotP g o.z o.w) ∧
      Sc B (rotQ g o.x o.y) ∧ Sc B (rotQ g o.z o.w)) := by
  rw [show 5-e=3-e+2 by omega]
  apply (choose g h true).seq
  intro B _ k
  apply ((restoreQ g k.1 k.2.2.1).both (restoreP g k.2.1 k.2.2.2)).map
  intro C l m
  exact ⟨times g.hh (plain (l k.1)),m.2,m.1,times g.hh (plain (l k.2.1))⟩

#print axioms realTurn
end ReflectFFT.Full

/-! ## DC, Nyquist and the equal angle -/

namespace ReflectFFT.Full
open Lean.Grind FmaFFT FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {I R : Type} [CommRing R] [Scalars R] {A B C : Ctx I R}
variable {a b c d x y z w : W I R} {t s : R} {m n : Nat}

variable {f : Bool}
def pick (f : Bool) (x y : W I R) := if f then x else y
def Oriented (A : Ctx I R) (f g : Bool) (a b : W I R) :=
  Half A g (pick f a b) (pick (!f) a b)
structure Edge (I R : Type) where
  lo : W I R
  hi : W I R
  re : W I R
  im : W I R
def Boundary (A : Ctx I R) (e : Edge I R) :=
  Axis A e.lo e.hi ∧ H A e.re ∧ H A e.im
def Heads (A : Ctx I R) (f g : Bool) (u v : Edge I R) :=
  Oriented A f true u.lo u.hi ∧ Oriented A (if g then f else !f) false v.lo v.hi

variable {u v : Edge I R} {g : Bool}
theorem Heads.up (h : Heads A f g u v) (l : Inc A B) : Heads B f g u v :=
  ⟨Half.up h.1 l,Half.up h.2 l⟩
theorem Boundary.up (h : Boundary A u) (l : Inc A B) : Boundary B u :=
  ⟨h.1.up l,h.2.1.up l,h.2.2.up l⟩

def edge (a b c : Edge I R) : Edge I R :=
  ⟨a.lo ⊞ b.lo,a.lo ⊟ b.lo,a.hi,c.lo⟩
def sumE (a b : Edge I R) : Edge I R :=
  ⟨a.lo ⊞ b.lo,a.hi ⊞ b.hi,a.re ⊞ b.re,a.im ⊞ b.im⟩
def diffE (a b : Edge I R) : Edge I R :=
  ⟨a.lo ⊟ b.lo,a.hi ⊟ b.hi,a.re ⊟ b.re,a.im ⊟ b.im⟩
def middle (a b : Edge I R) : Odd I R := ⟨a.re,∼b.im,a.im,b.re⟩
theorem orientClose (h : Oriented A f g x y) :
    Build A 1 (fun B => H B x ∧ H B y) := by
  cases f
  · exact (Half.close h).map (fun _ i k => ⟨.inl k,(Half.up h i).1⟩)
  · exact (Half.close h).map (fun _ i k => ⟨(Half.up h i).1,.inl k⟩)
theorem headClose (h : Heads A f g u v) :
    Build A 2 (fun B => (H B u.lo ∧ H B u.hi) ∧ (H B v.lo ∧ H B v.hi)) :=
  (orientClose h.1).both (orientClose h.2)

-- Select opposite outputs in the even children. The centre and tail
-- corrections are both available before the last two gates.
theorem evenEdge (ha : Axis A a b) (hc : Axis A c d) (g : Bool) :
    Build A 5 (fun B => B (a ⊞ c) ∧ B (b ⊟ d) ∧ H B (pick g a c) ∧ H B (pick g d b)) := by
  obtain ⟨x,y,hx,hy,rfl,rfl⟩ := ha
  obtain ⟨z,w,hz,hw,rfl,rfl⟩ := hc
  cases g
  · apply ((subG hx hy).both (addG hz hw)).seq (n:=3)
    intro B l h
    apply (addG (.inl h.1) (plain h.2)).seq (n:=2)
    intro C i k
    have m := addG (.inl k) (times two ((hy.up l).up i))
    have n := subG (.inl k) (times two ((hz.sc.up l).up i))
    rw [show x ⊟ y ⊞ (z ⊞ w) ⊞ (2:R) ⋆ y = x ⊞ y ⊞ (z ⊞ w) by wire_eq] at m
    rw [show x ⊟ y ⊞ (z ⊞ w) ⊟ (2:R) ⋆ z = x ⊟ y ⊟ (z ⊟ w) by wire_eq] at n
    exact (m.both n).map (fun _ j v => ⟨v.1,v.2,.inl (j (i h.2)),.inl (j (i h.1))⟩)
  · apply ((addG hx hy).both (subG hz hw)).seq (n:=3)
    intro B l h
    apply (addG (.inl h.1) (plain h.2)).seq (n:=2)
    intro C i k
    have m := addG (.inl k) (times two ((hw.up l).up i))
    have n := addG (H.flip (.inl k)) (times two ((hx.sc.up l).up i))
    rw [show x ⊞ y ⊞ (z ⊟ w) ⊞ (2:R) ⋆ w = x ⊞ y ⊞ (z ⊞ w) by wire_eq] at m
    rw [show ∼(x ⊞ y ⊞ (z ⊟ w)) ⊞ (2:R) ⋆ x = x ⊟ y ⊟ (z ⊟ w) by wire_eq] at n
    exact (m.both n).map (fun _ j v => ⟨v.1,v.2,.inl (j (i h.1)),.inl (j (i h.2))⟩)

def ends (f : Bool) (a b : W I R) := if f then a ⊞ b else a ⊟ b
theorem halves (h : A (ends f a b)) (k : A (ends g c d)) (ha : A a) (hd : A d) :
    Oriented A f true (a ⊞ b) (a ⊟ b) ∧ Oriented A g false (c ⊞ d) (c ⊟ d) := by
  constructor
  · refine ⟨.inl h,?_⟩
    have t := times two (plain ha)
    cases f <;> refine Eq.mpr (congrArg (Sc A) ?_) t <;> simp [pick] <;> wire_eq
  · refine ⟨.inl k,?_⟩
    cases g
    · refine Eq.mpr (congrArg (Sc A) ?_) (times (neg two) (plain hd))
      simp [pick]; wire_eq
    · refine Eq.mpr (congrArg (Sc A) ?_) (times two (plain hd))
      simp [pick]; wire_eq

theorem dcJoin (ha : A (a ⊞ b)) (hd : A (c ⊟ d))
    (h : H A (pick g a b)) (k : H A d) (f : Bool) :
    Build A 3 (fun B =>
      Oriented B f true (a ⊞ b ⊞ (c ⊞ d)) (a ⊞ b ⊟ (c ⊞ d)) ∧
      Oriented B (if g then !f else f) false (a ⊟ b ⊞ (c ⊟ d)) (a ⊟ b ⊟ (c ⊟ d))) := by
  let s : R := Rotation.sign f
  have hs : ok s := allowed f
  apply (addG (.inl ha) (times hs (plain hd))).seq (n:=2)
  intro B l u
  have p := addG (.inl u) (times (mul two hs) (k.sc.up l))
  rw [show a ⊞ b ⊞ s ⋆ (c ⊟ d) ⊞ (2*s) ⋆ d = ends f (a ⊞ b) (c ⊞ d) by
        cases f <;> simp [ends,s,Rotation.sign] <;> wire_eq] at p
  have q : Build B 1 (fun C => C (ends (if g then !f else f) (a ⊟ b) (c ⊟ d))) := by
    cases g
    · have r := subG (.inl u) (times two (h.sc.up l))
      rw [show a ⊞ b ⊞ s ⋆ (c ⊟ d) ⊟ (2:R) ⋆ pick false a b =
          ends f (a ⊟ b) (c ⊟ d) by cases f <;> simp [ends,pick,s,Rotation.sign] <;> wire_eq] at r
      exact r
    · have r := addG (H.flip (.inl u)) (times two (h.sc.up l))
      rw [show ∼(a ⊞ b ⊞ s ⋆ (c ⊟ d)) ⊞ (2:R) ⋆ pick true a b =
          ends (!f) (a ⊟ b) (c ⊟ d) by cases f <;> simp [ends,pick,s,Rotation.sign] <;> wire_eq] at r
      exact r
  exact (p.both q).map (fun _ i j => halves j.1 j.2 (i (l ha)) (i (l hd)))

#print axioms dcJoin

theorem diag (k : A (a ⊟ b)) (h : H A (pick g b a)) :
    Half A (!g) (a ⊟ b) (a ⊞ b) := by
  refine ⟨.inl k,?_⟩
  cases g
  · refine Eq.mpr (congrArg (Sc A) ?_) (times two h.sc); simp [pick]; wire_eq
  · refine Eq.mpr (congrArg (Sc A) ?_) (times (neg two) h.sc); simp [pick]; wire_eq

theorem qtr (ha : H A a) (hb : H A b) (k : A (c ⊟ d))
    (h : H A (pick g c d)) (ht : ok t) :
    Build A 6 (fun B => Twin B a b (t ⋆ c) (t ⋆ d)) := by
  apply (addG ha hb.sc).seq (n:=5)
  intro B l p
  have h' : Sc B (if g then a else b) := by cases g; exact hb.sc.up l; exact ha.sc.up l
  have u : Neg B g (t ⋆ c) (t ⋆ d) := by
    rw [Neg,show t ⋆ c ⊟ t ⋆ d = t ⋆ (c ⊟ d) by wire_eq]
    exact ⟨times ht (plain (l k)),by cases g <;> exact times ht (h.sc.up l)⟩
  exact finish ⟨p,h'⟩ u

variable {i j k l : Edge I R}
def Tips (A : Ctx I R) (f g : Bool) (t : R) (i j u v k l : Edge I R) :=
  Heads A f (!g) (sumE (edge i u v) (edge j k l)) (diffE (edge i u v) (edge j k l)) ∧
  Stored A 0 (middle (sumE (edge i u v) (edge j k l)) (diffE (edge i u v) (edge j k l))) ∧
  Twin A i.re j.re (t ⋆ u.hi) (t ⋆ k.hi) ∧ Twin A i.im j.im (t ⋆ v.hi) (t ⋆ l.hi)

theorem tips (hi : Boundary A i) (hj : Boundary A j)
    (hu : Heads A false g u v) (hk : Heads A true g k l) (ht : ok t) (f : Bool) :
    Build A 26 (fun B => Tips B f g t i j u v k l) := by
  -- Reverse the difference and both signs to use the retained Nyquist port.
  have po : Build A 3 (fun B => B (u.lo ⊟ k.lo) ∧ B (u.hi ⊟ k.hi)) := by
    apply (link2 (a:=u.hi) (b:=u.lo) (c:=k.hi) (d:=k.lo) (f:=true) hu.1 hk.1).map
    exact fun _ _ q => q.symm
  have vo : Build A 3 (fun B => B (v.lo ⊟ l.lo) ∧ B (v.hi ⊟ l.hi)) := by
    cases g
    · exact link2 (f:=false) hu.2 hk.2
    · exact (link2 (a:=v.hi) (b:=v.lo) (c:=l.hi) (d:=l.lo) (f:=false) hu.2 hk.2).map
        (fun _ _ q => q.symm)
  apply ((evenEdge hi.1 hj.1 g).both (po.both vo)).seq (n:=15)
  intro B inc h
  have vl : H B (pick g l.lo v.lo) := by
    cases g
    · exact ((hu.up inc).2).1
    · exact ((hk.up inc).2).1
  have vh : H B (pick g v.hi l.hi) := by
    cases g
    · exact ((hk.up inc).2).1
    · exact ((hu.up inc).2).1
  have q := dcJoin h.1.1 h.2.1.1 h.1.2.2.1 (k:=((hk.up inc).1).1) f
  have m := qtr (hi.2.1.up inc) (hj.2.1.up inc) h.2.1.2
    (g:=true) ((hu.up inc).1).1 ht
  have n := qtr (hi.2.2.up inc) (hj.2.2.up inc) h.2.2.2 (g:=g) vh ht
  apply (q.both (m.both n)).map
  intro C z r
  have s := diag h.1.2.1 h.1.2.2.2
  have w := diag h.2.2.1 vl
  have hd : Heads C f (!g) (sumE (edge i u v) (edge j k l)) (diffE (edge i u v) (edge j k l)) := by
    unfold Heads
    rw [show (if !g then f else !f) = (if g then !f else f) by cases g <;> rfl]
    simp only [sumE,diffE,edge]
    rw [show i.lo ⊞ u.lo ⊞ (j.lo ⊞ k.lo) = i.lo ⊞ j.lo ⊞ (u.lo ⊞ k.lo) by wire_eq,
        show i.lo ⊟ u.lo ⊞ (j.lo ⊟ k.lo) = i.lo ⊞ j.lo ⊟ (u.lo ⊞ k.lo) by wire_eq,
        show i.lo ⊞ u.lo ⊟ (j.lo ⊞ k.lo) = i.lo ⊟ j.lo ⊞ (u.lo ⊟ k.lo) by wire_eq,
        show i.lo ⊟ u.lo ⊟ (j.lo ⊟ k.lo) = i.lo ⊟ j.lo ⊟ (u.lo ⊟ k.lo) by wire_eq]
    exact r.1
  refine ⟨hd,⟨(s.up z).1,(w.up z).1.flip,.inr ⟨rfl,!g,s.up z,?_⟩⟩,r.2⟩
  change Half C (!g) (∼(∼(v.lo ⊟ l.lo))) (v.lo ⊞ l.lo)
  rw [show ∼(∼(v.lo ⊟ l.lo)) = v.lo ⊟ l.lo by wire_eq]
  exact w.up z

#print axioms tips
end ReflectFFT.Full
