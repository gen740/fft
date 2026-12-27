import ReflectPorts

/-! ## Two evaluations give scalar coordinates -/

namespace ReflectFFT.Full
open Lean.Grind FmaFFT FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {I R : Type} [CommRing R] [Scalars R] {A B C : Ctx I R}
variable {a b c d x y z w : W I R} {t s : R} {m n : Nat}

structure Z (I R : Type) where
  r : W I R
  s : W I R
abbrev Spec (I R : Type) := Nat → Z I R
def Z.bar (x : Z I R) : Z I R := ⟨x.r,∼x.s⟩
def Z.add (x y : Z I R) : Z I R := ⟨x.r ⊞ y.r,x.s ⊞ y.s⟩
def Z.sub (x y : Z I R) : Z I R := ⟨x.r ⊟ y.r,x.s ⊟ y.s⟩
def Z.mul (c : R) (x : Z I R) : Z I R := ⟨c ⋆ x.r,c ⋆ x.s⟩
def Z.turn (x : Z I R) : Z I R := ⟨∼x.s,x.r⟩
def Z.val (i : R) (x : Z I R) := x.r ⊞ i ⋆ x.s
omit [CommRing R] [Scalars R] in
theorem Z.eq {x y : Z I R} (a : x.r = y.r) (b : x.s = y.s) : x = y := by
  cases x; cases y; cases a; cases b; rfl

def front (r : Nat) (F : Spec I R) : Edge I R :=
  ⟨(F 0).r,(F (2*r)).r,(F r).r,(F r).s⟩
def sums (D G : Spec I R) : Spec I R := fun k => (D k).add (G k)
def diffs (D G : Spec I R) : Spec I R := fun k => (D k).sub (G k)
def odd (U V : Spec I R) (k : Nat) : Odd I R :=
  ⟨(U k).r,∼(V k).s,(U k).s,(V k).r⟩

-- The only global data are scalar constants and identities of roots.
-- Index m denotes length 4*2^m. The two tables have opposite phases.
structure Roots (R : Type) [CommRing R] [Scalars R] where
  i : R
  half : R
  h : R
  ii : i*i = -1
  div : 2*half = 1
  hh : 2*h*h = 1
  hc : ok h
  w : Nat → R
  v : Nat → R
  inv : ∀ m, w m * v m = 1
  quarter : ∀ m, w m ^ (2^m) = i
  back : ∀ m, v m ^ (2^m) = -i
  square : ∀ m, w (m+1)^2 = w m
  squareV : ∀ m, v (m+1)^2 = v m
  eighth : ∀ m, w (m+1) ^ (2^m) = h+i*h
  eighthV : ∀ m, v (m+1) ^ (2^m) = h-i*h
  angle : Nat → Nat → Angle R
  phase : ∀ m k, 0 < k → k < 2^(m+1) →
    let g := angle m k
    w (m+2)^k = g.h+i*(g.h*g.t) ∧ v (m+2)^k = g.h-i*(g.h*g.t)

variable (T : Roots R)
def spec (m : Nat) (x : Nat → W I R) : Spec I R := fun k =>
  let a := FT (4*2^m) x (T.w m) k
  let b := FT (4*2^m) x (T.v m) k
  ⟨T.half ⋆ (a ⊞ b), (-T.i*T.half) ⋆ (a ⊟ b)⟩

theorem pos (m : Nat) (x : Nat → W I R) (k : Nat) :
    Z.val T.i (spec T m x k) = FT (4*2^m) x (T.w m) k := by
  have := T.ii; have := T.div
  funext; simp only [Z.val,spec,scale,plus,sub]; grind
theorem invPow (m k : Nat) : (T.w m)^k * (T.v m)^k = 1 := by
  induction k with
  | zero => simp only [Semiring.pow_zero,Semiring.mul_one]
  | succ k h =>
    rw [Semiring.pow_succ,Semiring.pow_succ]
    have := T.inv m; grind

omit [Scalars R] in
theorem period (w i : R) (h : w ^ (2^m) = i) (hi : i*i = -1) :
    w^(4*2^m) = 1 := by
  rw [show 4*2^m = 2^m+2^m+(2^m+2^m) by omega,Semiring.pow_add,Semiring.pow_add,h]
  grind

theorem bar (m : Nat) (x : Nat → W I R) (k : Nat) (hk : k ≤ 4*2^m) :
    spec T m x (4*2^m-k) = (spec T m x k).bar := by
  have eq (a b : R) (p : a^(4*2^m) = 1) (q : a^k*b^k = 1) :
      a^(4*2^m-k) = b^k := by
    have g : a^(4*2^m-k)*a^k = 1 := by rw [←Semiring.pow_add,Nat.sub_add_cancel hk,p]
    exact calc
      _ = a^(4*2^m-k)*(a^k*b^k) := by rw [q,Semiring.mul_one]
      _ = _ := by rw [←Semiring.mul_assoc,g,Semiring.one_mul]
  have u := eq _ _ (period _ _ (T.quarter m) T.ii) (invPow T m k)
  have v := eq (T.v m) (T.w m) (period _ _ (T.back m) (by have := T.ii; grind))
    (by have := invPow T m k; grind)
  apply Z.eq <;> funext <;> simp only [spec,FT,bin,Z.bar,u,v,scale,plus,minus,sub] <;> grind

theorem zeroS (m : Nat) (x : Nat → W I R) :
    (spec T m x 0).s = (fun _ => 0) ∧ (spec T m x (2*2^m)).s = (fun _ => 0) := by
  have h := bar T m x (2*2^m) (by omega)
  rw [show 4*2^m-2*2^m = 2*2^m by omega] at h
  constructor
  · funext; simp only [spec,FT,bin,Semiring.pow_zero,scale,sub]; grind
  · funext j
    have g := congrArg (fun z => z.s j) h
    simp only [Z.bar,minus] at g
    let b := (spec T m x (2*2^m)).s j
    change b = -b at g
    have p : b+b=0 := (congrArg (fun z => b+z) g).trans (by grind)
    exact calc
      b = T.half*(b+b) := by rw [show T.half*(b+b) = 2*T.half*b by grind,T.div,Semiring.one_mul]
      _ = 0 := by rw [p]; grind

-- The two applications of fourBins use opposite roots on identical inputs.
def Formula (F E U V : Spec I R) (r k : Nat) (a b : R) :=
  let P := ((U k).mul a).add ((V k).turn.mul b)
  let Q := ((U k).mul (-b)).add ((V k).turn.mul a)
  F k = (E k).add P ∧ F (k+2*r) = (E k).sub P ∧
  F (k+r) = (E (k+r)).add Q ∧ F (k+3*r) = (E (k+r)).sub Q

def Child (T : Roots R) (m : Nat) (x : Nat → W I R) :=
  spec T (m+1) (ev x)
def U (T : Roots R) (m : Nat) (x : Nat → W I R) :=
  sums (spec T m (FmaFFT.Circuit.left x)) (spec T m (FmaFFT.Circuit.right x (2^(m+2))))
def V (T : Roots R) (m : Nat) (x : Nat → W I R) :=
  diffs (spec T m (FmaFFT.Circuit.left x)) (spec T m (FmaFFT.Circuit.right x (2^(m+2))))

theorem formula (m k : Nat) (x : Nat → W I R) (a b : R)
    (p : T.w (m+2)^k = a+T.i*b) (q : T.v (m+2)^k = a-T.i*b) :
    Formula (spec T (m+2) x) (Child T m x) (U T m x) (V T m x) (2^(m+2)) k a b := by
  have ii : T.i^2 = -1 := by have := T.ii; grind
  have unit : a^2+b^2 = 1 := by
    have h := invPow T (m+2) k
    rw [p,q] at h; grind
  have f (j : I) := fourBins (fun l => x l j) _ k (Nat.two_pow_pos _) _ _ a b
    ii (T.quarter (m+2)) p unit
  have g (j : I) := fourBins (fun l => x l j) _ k (Nat.two_pow_pos _) _ _ a b
    (by rw [show (-T.i)^2=T.i^2 by grind,ii]) (T.back (m+2))
    (by rw [q]; grind) unit
  have w4 : T.w (m+2)^4 = T.w m := by
    rw [show T.w (m+2)^4 = (T.w (m+2)^2)^2 by grind,T.square,T.square]
  have v4 : T.v (m+2)^4 = T.v m := by
    rw [show T.v (m+2)^4 = (T.v (m+2)^2)^2 by grind,T.squareV,T.squareV]
  have h : 4*2^(m+1)=2*2^(m+2) := by simp only [Nat.pow_succ]; omega
  have l : 4*2^m=2^(m+2) := by simp only [Nat.pow_succ]; omega
  have t := T.ii
  unfold Formula
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> apply Z.eq <;> funext j <;>
    simp only [Child,U,V,sums,diffs,spec,Z.add,Z.sub,Z.turn,Z.mul,FT,ev,FmaFFT.Circuit.left,
      FmaFFT.Circuit.right,scale,plus,sub,minus,h,l] <;>
    have r := f j <;> have s := g j <;>
    simp only [w4,v4,T.square,T.squareV] at r s <;> unfold minusOne at r s <;>
    simp only [r.1,s.1,r.2.1,s.2.1,r.2.2.1,s.2.2.1,r.2.2.2,s.2.2.2] <;> grind -ext

#print axioms formula
end ReflectFFT.Full

/-! ## Boundary and interior formulas -/

namespace ReflectFFT.Full
open Lean.Grind FmaFFT FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {I R : Type} [CommRing R] [Scalars R] {A B C : Ctx I R}
variable {a b c d x y z w : W I R} {t s : R} {m n : Nat}

def Mirror (m : Nat) (F : Spec I R) :=
  ∀ k, k ≤ 4*m → F (4*m-k) = (F k).bar
def P (g : Angle R) (o : Odd I R) : Z I R :=
  ⟨rotP g o.x o.y,rotP g o.z o.w⟩
def Q (g : Angle R) (o : Odd I R) : Z I R :=
  ⟨rotQ g o.x o.y,rotQ g o.z o.w⟩
structure Shape (h : R) (g : Nat → Angle R) (s : Nat) (F E U V : Spec I R) : Prop where
  mirror : Mirror (4*s) F
  edgeEq : front (4*s) F = edge (front (2*s) E) (front s U) (front s V)
  halfEq : F (2*s) = (E (2*s)).add ((Z.mk (U (2*s)).r (V (2*s)).r).mul h) ∧
           F (2*s+2*(4*s)) = (E (2*s)).sub ((Z.mk (U (2*s)).r (V (2*s)).r).mul h)
  band : ∀ k, 0 < k → k < 2*s →
    F k = (E k).add (P (g k) (odd U V k)) ∧
    F (k+2*(4*s)) = (E k).sub (P (g k) (odd U V k)) ∧
    F (k+4*s) = (E (k+4*s)).add (Q (g k) (odd U V k)) ∧
    F (k+3*(4*s)) = (E (k+4*s)).sub (Q (g k) (odd U V k))

theorem shape (T : Roots R) (m : Nat) (x : Nat → W I R) :
    Shape T.h (T.angle m) (2^m) (spec T (m+2) x) (Child T m x) (U T m x) (V T m x) := by
  have size : 2^(m+2) = 4*2^m := by simp only [Nat.pow_succ]; omega
  have half : 2^(m+1) = 2*2^m := by rw [Nat.pow_succ,Nat.mul_comm]
  constructor
  · unfold Mirror; rw [←size]; exact bar T _ _
  · have z := formula T m 0 x 1 0 (by grind) (by grind)
    rw [size] at z
    simp only [Formula,Nat.zero_add] at z
    have e := (zeroS T (m+1) (ev x)).2
    rw [half,show 2*(2*2^m)=4*2^m by omega] at e
    change (Child T m x (4*2^m)).s = _ at e
    have y : (V T m x 0).s = (fun _ => 0) := by
      simp only [V,diffs,Z.sub,(zeroS T m _).1]
      wire_eq
    unfold front
    rw [z.1,z.2.1,z.2.2.1]
    simp only [edge,Z.add,Z.mul,Z.turn,Z.sub,e,y,show 2*(2*2^m)=4*2^m by omega]
    congr 1 <;> wire_eq
  · have z := formula T m (2*2^m) x T.h T.h (half ▸ T.eighth (m+1)) (half ▸ T.eighthV (m+1))
    rw [size] at z
    have y : (V T m x (2*2^m)).s = (fun _ => 0) := by
      simp only [V,diffs,Z.sub,(zeroS T m _).2]; wire_eq
    have u : (U T m x (2*2^m)).s = (fun _ => 0) := by
      simp only [U,sums,Z.add,(zeroS T m _).2]; wire_eq
    simp only [Formula] at z
    rw [z.1,z.2.1]
    constructor <;> apply Z.eq <;> simp only [Z.add,Z.sub,Z.turn,Z.mul,y,u] <;> wire_eq
  · intro k hk hl
    obtain ⟨p,q⟩ := T.phase m k hk (by omega)
    have z := formula T m k x _ _ p q
    rw [size] at z
    simp only [Formula] at z
    rw [z.1,z.2.1,z.2.2.1,z.2.2.2]
    refine ⟨?_,?_,?_,?_⟩ <;> apply Z.eq <;>
      simp only [Z.add,Z.sub,Z.turn,Z.mul,P,Q,odd,rotP,rotQ,Full.p,Full.q] <;> wire_eq

#print axioms shape
end ReflectFFT.Full

/-! ## Coverage and gate accounting for frequency groups -/

namespace ReflectFFT.Full
open Lean.Grind FmaFFT FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {I R : Type} [CommRing R] [Scalars R] {A B C : Ctx I R}
variable {a b c d x y z w : W I R} {t s : R} {m n : Nat}

variable {r k e : Nat} {F G E D L M N O : Spec I R} {f g : Bool}
def Ax (A : Ctx I R) (u v : Z I R) := Axis A u.r v.r ∧ Axis A u.s v.s
def Held (A : Ctx I R) (u : Z I R) := H A u.r ∧ H A u.s
def Both (A : Ctx I R) (u v : Z I R) := Held A (u.add v) ∧ Held A (u.sub v)
def RealOpen (A : Ctx I R) (r : Nat) (F : Spec I R) :=
  Boundary A (front r F) ∧ ∀ k, 0 < k → k < r → Ax A (F k) (F (k+2*r))
def PairOpen (A : Ctx I R) (r e : Nat) (f g : Bool) (F G : Spec I R) :=
  Heads A f g (sumE (front r F) (front r G)) (diffE (front r F) (front r G)) ∧
  Stored A e (middle (sumE (front r F) (front r G)) (diffE (front r F) (front r G))) ∧
  ∀ k, 0 < k → k < 2*r → k ≠ r → Both A (F k) (G k)

-- Cost on the next level. Only the middle port has a special rate.
def rate (r e k : Nat) := if k = r then e else 1
theorem rateBound (h : e ≤ 1) : rate r e k ≤ 1 := by unfold rate; split <;> omega
theorem interior (p : 0 < r) (j n : Nat) (P : Nat → Ctx I R → Prop)
    (act : ∀ k, 0 < k → k < 2*r → Build A (n+j*(1-rate r e k)) (P k)) :
    Build A ((2*r-1)*n+j*(1-e)) (fun B => ∀ k, 0 < k → k < 2*r → P k B) := by
  have lo : Build A ((r-1)*n) (fun B => ∀ k, k < r-1 → P (k+1) B) := by
    apply bundle (fun k => P (k+1))
    intro k hk
    simpa [rate,show k+1 ≠ r by omega] using act (k+1) (by omega) (by omega)
  have hi : Build A ((r-1)*n) (fun B => ∀ k, k < r-1 → P (r+1+k) B) := by
    apply bundle (fun k => P (r+1+k))
    intro k hk
    simpa [rate,show r+1+k ≠ r by omega] using act (r+1+k) (by omega) (by omega)
  have mid := act r p (by omega)
  simp only [rate,↓reduceIte] at mid
  rw [show 2*r-1 = (r-1)+(r-1)+1 by omega,Nat.add_mul,Nat.add_mul,Nat.one_mul,Nat.add_assoc _ n]
  apply ((lo.both hi).both mid).map
  intro B _ h k hk hl
  by_cases a : k=r
  · subst k; exact h.2
  by_cases b : k<r
  · rw [show k=k-1+1 by omega]; exact h.1.1 _ (by omega)
  rw [show k=r+1+(k-(r+1)) by omega]; exact h.1.2 _ (by omega)

theorem stored (h : PairOpen A r e f g F G) (p : 0 < k) (q : k < 2*r) :
    Stored A (rate r e k) (odd (sums F G) (diffs F G) k) := by
  unfold rate
  split
  · subst k; exact h.2.1
  · rename_i u
    have t := h.2.2 _ p q u
    exact ⟨t.2.1,t.2.2.flip,.inl ⟨rfl,t.1.1,t.1.2⟩⟩

-- A single index k supplies the four bins k+j*4r. Reflection
-- provides their four opposites, including the reversed second pair.
theorem foldReal (h : Mirror (4*r) F) (a : Boundary A (front (4*r) F))
    (b : Ax A (F (2*r)) (F (2*r+2*(4*r))))
    (c : ∀ k, 0 < k → k < 2*r → Ax A (F k) (F (k+2*(4*r))) ∧
      Ax A (F (k+4*r)) (F (k+3*(4*r)))) :
    RealOpen A (4*r) F := by
  refine ⟨a,?_⟩
  intro j hj hk
  by_cases d : j = 2*r
  · subst j; exact b
  by_cases l : j < 2*r
  · exact (c j hj l).1
  let k := 4*r-j
  have u := (c k (by unfold k; omega) (by unfold k; omega)).2
  have i := h (k+3*(4*r)) (by unfold k; omega)
  have v := h (k+4*r) (by unfold k; omega)
  rw [show 4*(4*r)-(k+3*(4*r)) = j by unfold k; omega] at i
  rw [show 4*(4*r)-(k+4*r) = j+2*(4*r) by unfold k; omega] at v
  rw [i,v]
  exact ⟨u.1.rev,u.2.rev.flip⟩

omit [Scalars R] in
theorem Both.bar {u v : Z I R} (h : Both A u v) : Both A u.bar v.bar := by
  refine ⟨⟨h.1.1,?_⟩,⟨h.2.1,?_⟩⟩
  · rw [show (u.bar.add v.bar).s = ∼(u.add v).s by simp only [Z.add,Z.bar]; wire_eq]
    exact h.1.2.flip
  · rw [show (u.bar.sub v.bar).s = ∼(u.sub v).s by simp only [Z.sub,Z.bar]; wire_eq]
    exact h.2.2.flip

omit [Scalars R] in
theorem cover (P : Nat → Prop)
    (b : P (2*r) ∧ P (2*r+2*(4*r)))
    (c : ∀ k, 0 < k → k < 2*r → P k ∧ P (k+2*(4*r)) ∧ P (k+4*r) ∧ P (k+3*(4*r)))
    (rev : ∀ j, j ≤ 4*(4*r) → P j → P (4*(4*r)-j))
    (j : Nat) (hj : 0 < j) (hk : j < 2*(4*r)) (hne : j ≠ 4*r) : P j := by
  by_cases e : j < 2*r
  · exact (c j hj e).1
  by_cases m : j=2*r
  · subst j; exact b.1
  by_cases d : j<4*r
  · have a := rev _ (by omega) (c (4*r-j) (by omega) (by omega)).2.2.2
    rwa [show 4*(4*r)-(4*r-j+3*(4*r))=j by omega] at a
  by_cases l : j<6*r
  · have a := (c (j-4*r) (by omega) (by omega)).2.2.1
    rwa [show j-4*r+4*r=j by omega] at a
  by_cases t : j=6*r
  · have a := rev _ (by omega) b.2
    rwa [show 4*(4*r)-(2*r+2*(4*r))=j by omega] at a
  have a := rev _ (by omega) (c (8*r-j) (by omega) (by omega)).2.1
  rwa [show 4*(4*r)-(8*r-j+2*(4*r))=j by omega] at a

#print axioms foldReal
end ReflectFFT.Full
