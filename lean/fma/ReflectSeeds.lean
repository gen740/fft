import ReflectMerge

/-! ## Four-point open circuits -/

namespace ReflectFFT.Full
open Lean.Grind FmaFFT FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {I R : Type} [CommRing R] [Scalars R] {A B C : Ctx I R}
variable {a b c d x y z w : W I R} {t s : R} {m n : Nat}

def Input (A : Ctx I R) (m : Nat) (x : Nat → W I R) := ∀ k, k < 4*2^m → A (x k)
theorem onePort (u : Axis A a b) (f g : Bool) :
    Build A 1 (fun B => Oriented B f g a b) := by
  cases f
  · exact u.rev.openLo g
  · exact u.openLo g
theorem openHeads {u v : Edge I R} (a : Axis A u.lo u.hi) (b : Axis A v.lo v.hi) (f : Bool) :
    Build A 2 (fun B => Heads B f true u v) :=
  (onePort a f true).both (onePort b f false)

theorem dcSeed (l : A (a ⊞ b)) (r : A (c ⊟ d)) (u : A a) (v : A c) (f : Bool) :
    Build A 3 (fun B =>
      Oriented B f true (a ⊞ b ⊞ (c ⊞ d)) (a ⊞ b ⊟ (c ⊞ d)) ∧
      Oriented B f false (a ⊟ b ⊞ (c ⊟ d)) (a ⊟ b ⊟ (c ⊟ d))) := by
  let s : R := Rotation.sign f
  have hs : ok s := allowed f
  apply (subG (.inl l) (times hs (plain r))).seq (n:=2)
  intro B i h
  have p := addG (.inl h) (times (mul two hs) (plain (i v)))
  have q := addG (H.flip (.inl h)) (times two (plain (i u)))
  rw [show a ⊞ b ⊟ s ⋆ (c ⊟ d) ⊞ (2*s) ⋆ c = ends f (a ⊞ b) (c ⊞ d) by
      cases f <;> simp [ends,s,Rotation.sign] <;> wire_eq] at p
  rw [show ∼(a ⊞ b ⊟ s ⋆ (c ⊟ d)) ⊞ (2:R) ⋆ a = ends f (a ⊟ b) (c ⊟ d) by
      cases f <;> simp [ends,s,Rotation.sign] <;> wire_eq] at q
  exact (p.both q).map (fun _ j k => halves k.1 k.2 (j (i l)) (j (i r)))

variable (T : Roots R) (X Y : Nat → W I R)
def d4 (x : Nat → W I R) := x 0 ⊞ x 2
def e4 (x : Nat → W I R) := x 1 ⊞ x 3
def at4 (x : Nat → W I R) : Edge I R := ⟨d4 x ⊞ e4 x,d4 x ⊟ e4 x,x 0 ⊟ x 2,x 1 ⊟ x 3⟩

theorem fourEdge : front 1 (spec T 0 X) = at4 X := by
  have h := T.quarter 0
  have v := T.back 0
  simp only [Nat.pow_zero,Semiring.pow_one] at h v
  have := T.ii; have := T.div
  simp only [front,at4,spec,h,v]
  congr 1 <;> funext <;>
    simp only [FT,bin,d4,e4,plus,sub,scale,Nat.reduceMul,evalAt,Semiring.pow_succ,Semiring.pow_zero] <;>
    grind -ext

theorem baseReal4 (u : Input A 0 X) :
    Build A 4 (fun B => RealOpen B 1 (spec T 0 X)) := by
  apply ((pmG (.inl (u 0 (by decide))) (plain (u 2 (by decide)))).both
    (pmG (.inl (u 1 (by decide))) (plain (u 3 (by decide))))).map
  intro B _ h
  unfold RealOpen
  rw [fourEdge]
  exact ⟨⟨⟨_,_,.inl h.1.1,plain h.2.1,rfl,rfl⟩,.inl h.1.2,.inl h.2.2⟩,by intro k p q; omega⟩

-- Five gates for each parity class of the two four-point copies.
theorem parity4 (u : A a) (v : A b) (w : A c) (z : A d) (f : Bool) :
    Build A 5 (fun B => B (a ⊞ b) ∧ B (d ⊟ c) ∧ B (a ⊟ b ⊟ (c ⊟ d)) ∧
      B (ends f (a ⊞ b) (c ⊞ d))) := by
  apply ((addG (.inl u) (plain v)).both (subG (.inl z) (plain w))).seq (n:=3)
  intro B l h
  apply (addG (.inl h.1) (plain h.2)).seq (n:=2)
  intro C i p
  have y := subG (.inl p) (times two (plain (i (l v))))
  rw [show a ⊞ b ⊞ (d ⊟ c) ⊟ (2:R) ⋆ b = a ⊟ b ⊟ (c ⊟ d) by wire_eq] at y
  have k : Build C 1 (fun D => D (ends f (a ⊞ b) (c ⊞ d))) := by
    cases f
    · have t := subG (.inl p) (times two (plain (i (l z))))
      rw [show a ⊞ b ⊞ (d ⊟ c) ⊟ (2:R) ⋆ d = a ⊞ b ⊟ (c ⊞ d) by wire_eq] at t
      exact t
    · have t := addG (.inl p) (times two (plain (i (l w))))
      rw [show a ⊞ b ⊞ (d ⊟ c) ⊞ (2:R) ⋆ c = a ⊞ b ⊞ (c ⊞ d) by wire_eq] at t
      exact t
  exact (y.both k).map (fun _ j s => ⟨j (i h.1),j (i h.2),s⟩)

theorem basePair4 (u : Input A 0 X) (v : Input A 0 Y) (f : Bool) :
    Build A 13 (fun B => PairOpen B 1 0 f true (spec T 0 X) (spec T 0 Y)) := by
  have a := parity4 (u 0 (by decide)) (u 2 (by decide)) (v 0 (by decide)) (v 2 (by decide)) true
  have b := parity4 (u 1 (by decide)) (u 3 (by decide)) (v 1 (by decide)) (v 3 (by decide)) false
  apply (a.both b).seq (n:=3)
  intro B _ w
  apply (dcSeed (a:=d4 X) (b:=d4 Y) (c:=e4 X) (d:=e4 Y) w.1.2.2.2 w.2.2.2.2 w.1.1 w.2.1 f).map
  intro C i h
  unfold PairOpen
  rw [fourEdge,fourEdge]
  refine ⟨?_,?_,by intro k p q y; omega⟩
  · simp only [Heads,sumE,diffE,at4,↓reduceIte]
    rw [show d4 X ⊞ e4 X ⊞ (d4 Y ⊞ e4 Y) = d4 X ⊞ d4 Y ⊞ (e4 X ⊞ e4 Y) by wire_eq,
        show d4 X ⊟ e4 X ⊞ (d4 Y ⊟ e4 Y) = d4 X ⊞ d4 Y ⊟ (e4 X ⊞ e4 Y) by wire_eq,
        show d4 X ⊞ e4 X ⊟ (d4 Y ⊞ e4 Y) = d4 X ⊟ d4 Y ⊞ (e4 X ⊟ e4 Y) by wire_eq,
        show d4 X ⊟ e4 X ⊟ (d4 Y ⊟ e4 Y) = d4 X ⊟ d4 Y ⊟ (e4 X ⊟ e4 Y) by wire_eq]
    exact h
  · have y (j k : Nat) (t : B (Y k ⊟ Y j)) : H C (pick true (Y j ⊟ Y k) (X j ⊟ X k)) := by
      right; rw [show ∼(pick true (Y j ⊟ Y k) (X j ⊟ X k)) = Y k ⊟ Y j by simp [pick]; wire_eq]
      exact i t
    have r := diag (i w.1.2.2.1) (y 0 2 w.1.2.1)
    have s := diag (i w.2.2.2.1) (y 1 3 w.2.2.1)
    refine ⟨r.1,s.1.flip,.inr ⟨rfl,false,r,?_⟩⟩
    simp only [middle,sumE,diffE,at4]
    rw [show ∼(∼(X 1 ⊟ X 3 ⊟ (Y 1 ⊟ Y 3))) = X 1 ⊟ X 3 ⊟ (Y 1 ⊟ Y 3) by wire_eq]
    exact s

#print axioms basePair4
end ReflectFFT.Full

/-! ## Eight-point coordinate identities -/

namespace ReflectFFT.Full
open Lean.Grind FmaFFT FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {I R : Type} [CommRing R] [Scalars R] {A B C : Ctx I R}
variable {a b c d x y z w : W I R} {t s : R} {m n : Nat}
variable (T : Roots R) (X Y : Nat → W I R)
def aa (x : Nat → W I R) := x 0 ⊞ x 4
def bb (x : Nat → W I R) := x 2 ⊞ x 6
def cc (x : Nat → W I R) := x 1 ⊞ x 5
def dd (x : Nat → W I R) := x 3 ⊞ x 7
def d8 (x : Nat → W I R) := aa x ⊞ bb x
def e8 (x : Nat → W I R) := cc x ⊞ dd x
def at8 (x : Nat → W I R) : Edge I R := ⟨d8 x ⊞ e8 x,d8 x ⊟ e8 x,aa x ⊟ bb x,cc x ⊟ dd x⟩
def cos8 (x : Nat → W I R) := (x 1 ⊟ x 5) ⊞ (x 7 ⊟ x 3)
def sin8 (x : Nat → W I R) := (x 1 ⊟ x 5) ⊟ (x 7 ⊟ x 3)
def lead8 (h : R) (x : Nat → W I R) : Z I R :=
  ⟨x 0 ⊟ x 4 ⊞ h ⋆ cos8 x,x 2 ⊟ x 6 ⊞ h ⋆ sin8 x⟩
def tail8 (h : R) (x : Nat → W I R) : Z I R :=
  ⟨x 0 ⊟ x 4 ⊟ h ⋆ cos8 x,x 2 ⊟ x 6 ⊟ h ⋆ sin8 x⟩

set_option maxHeartbeats 3000000 in
theorem eightLaw :
    front 2 (spec T 1 X) = at8 X ∧ spec T 1 X 1 = lead8 T.h X ∧
    spec T 1 X 5 = tail8 T.h X ∧ spec T 1 X 3 = (tail8 T.h X).bar := by
  have h := T.eighth 0
  have v := T.eighthV 0
  simp only [Nat.pow_zero,Semiring.pow_one] at h v
  have p := T.ii; have q := T.div; have u := T.hh
  have e : spec T 1 X 5 = tail8 T.h X := by
    have a : T.w 1 ^ 5 = -(T.h+T.i*T.h) := by
      rw [show 5=1+4 by decide,Semiring.pow_add,Semiring.pow_one,h]
      have r := T.quarter 1
      rw [h] at r; rw [show (T.h+T.i*T.h)^4 = ((T.h+T.i*T.h)^(2^1))^2 by grind,r]; grind
    have b : T.v 1 ^ 5 = -(T.h-T.i*T.h) := by
      rw [show 5=1+4 by decide,Semiring.pow_add,Semiring.pow_one,v]
      have r := T.back 1
      rw [v] at r; rw [show (T.h-T.i*T.h)^4 = ((T.h-T.i*T.h)^(2^1))^2 by grind,r]; grind
    apply Z.eq <;> funext <;>
      simp only [tail8,cos8,sin8,spec,scale,plus,sub,FT,bin,Nat.reduceMul,a,b,
        evalAt,Semiring.pow_succ,Semiring.pow_zero] <;> grind -ext
  have y := bar T 1 X 5 (by decide)
  rw [e] at y
  refine ⟨?_,?_,e,y⟩
  · simp only [front,at8,spec]
    congr 1 <;> funext <;>
      simp only [d8,e8,aa,bb,cc,dd,plus,sub,scale,FT,bin,Nat.reduceMul,h,v,evalAt,
        Semiring.pow_succ,Semiring.pow_zero] <;> grind -ext
  · apply Z.eq <;> funext <;>
      simp only [lead8,cos8,sin8,spec,scale,plus,sub,FT,bin,Nat.reduceMul,h,v,
        evalAt,Semiring.pow_succ,Semiring.pow_zero] <;> grind -ext

#print axioms eightLaw
end ReflectFFT.Full
