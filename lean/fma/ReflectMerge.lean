import ReflectSpectrum

/-! ## One real lane -/

namespace ReflectFFT.Full
open Lean.Grind FmaFFT FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {I R : Type} [CommRing R] [Scalars R] {A B C : Ctx I R}
variable {a b c d x y z w : W I R} {t s : R} {m n : Nat}
variable {r k e : Nat} {F G E D L M N O : Spec I R} {f g : Bool}
  {h : R} {j : Nat → Angle R}

theorem axClose {u v : Z I R} (h : Ax A u v) :
    Build A 4 (fun B => Held B u ∧ Held B v) := by
  apply (h.1.close.both h.2.close).map
  exact fun _ _ k => ⟨⟨.inl k.1.1,.inl k.2.1⟩,⟨.inl k.1.2,.inl k.2.2⟩⟩

theorem mergeReal (hr : 0 < r) (he : e ≤ 1) (hc : ok h)
    (form : Shape h j r F E (sums L M) (diffs L M))
    (u : RealOpen A (2*r) E) (v : PairOpen A r e f g L M) :
    Build A (16*r-3-e) (fun B => RealOpen B (4*r) F) := by
  have ends : Build A 4 (fun B => Boundary B (front (4*r) F) ∧
      Ax B (F (2*r)) (F (2*r+2*(4*r)))) := by
    apply (u.1.1.close.both (headClose v.1)).map
    intro B l p
    rw [form.edgeEq,form.halfEq.1,form.halfEq.2]
    have b := u.1.up l
    exact ⟨⟨⟨_,_,.inl p.1.1,p.2.1.1.sc,rfl,rfl⟩,.inl p.1.2,p.2.2.1⟩,
      ⟨_,_,b.2.1,times hc p.2.1.2.sc,rfl,rfl⟩,⟨_,_,b.2.2,times hc p.2.2.2.sc,rfl,rfl⟩⟩
  let act := fun k (B : Ctx I R) =>
    Ax B (F k) (F (k+2*(4*r))) ∧ Ax B (F (k+4*r)) (F (k+3*(4*r)))
  have bands : Build A ((2*r-1)*8+1*(1-e)) (fun B => ∀ k, 0 < k → k < 2*r → act k B) := by
    apply interior hr 1 8 act
    intro k a b
    have z := form.band k a b
    have q := rateBound (r:=r) (k:=k) he
    rw [show 8+1*(1-rate r e k)=4+(5-rate r e k) by omega]
    apply ((axClose (u.2 k a b)).both (realTurn (j k) (stored v a b) q)).map
    intro B _ p
    unfold act
    rw [z.1,z.2.1,z.2.2.1,z.2.2.2,show 4*r=2*(2*r) by omega]
    exact ⟨⟨⟨_,_,p.1.1.1,p.2.1,rfl,rfl⟩,⟨_,_,p.1.1.2,p.2.2.1,rfl,rfl⟩⟩,
      ⟨_,_,p.1.2.1,p.2.2.2.1,rfl,rfl⟩,⟨_,_,p.1.2.2,p.2.2.2.2,rfl,rfl⟩⟩
  rw [show 16*r-3-e=4+((2*r-1)*8+1*(1-e)) by omega]
  exact (ends.both bands).map (fun _ _ p => foldReal form.mirror p.1.1 p.1.2 p.2)

#print axioms mergeReal
end ReflectFFT.Full

/-! ## Walsh sum and difference -/

namespace ReflectFFT.Full
open Lean.Grind FmaFFT FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {I R : Type} [CommRing R] [Scalars R] {A B C : Ctx I R}
variable {a b c d x y z w : W I R} {t s : R} {m n : Nat}
variable {r k e : Nat} {F G E D L M N O : Spec I R} {f g : Bool}
  {h : R} {j : Nat → Angle R}

-- Convert scalar rows to both coordinates of the two completed butterflies.
omit [Scalars R] in
theorem bothPair {u v p q : Z I R}
    (x : Twin A u.r v.r p.r q.r) (y : Twin A u.s v.s p.s q.s) :
    Both A (u.add p) (v.add q) ∧ Both A (u.sub p) (v.sub q) := by
  simp only [Both,Held,Z.add,Z.sub]
  refine ⟨⟨⟨.inl ?_,.inl ?_⟩,⟨.inl ?_,.inl ?_⟩⟩,⟨⟨.inl ?_,.inl ?_⟩,⟨.inl ?_,.inl ?_⟩⟩⟩
  · refine Eq.mpr (congrArg A ?_) x.1.1; wire_eq
  · refine Eq.mpr (congrArg A ?_) y.1.1; wire_eq
  · refine Eq.mpr (congrArg A ?_) x.2.1; wire_eq
  · refine Eq.mpr (congrArg A ?_) y.2.1; wire_eq
  · refine Eq.mpr (congrArg A ?_) x.1.2; wire_eq
  · refine Eq.mpr (congrArg A ?_) y.1.2; wire_eq
  · refine Eq.mpr (congrArg A ?_) x.2.2; wire_eq
  · refine Eq.mpr (congrArg A ?_) y.2.2; wire_eq

theorem pairBand {a b c d : Z I R} {u v : Odd I R} (l : Angle R) (he : e ≤ 1)
    (ax : Ax A a b) (ay : Ax A c d) (hu : Stored A e u) (hv : Stored A e v) :
    Build A (40+2*(1-e)) (fun B =>
      Both B (a.add (P l u)) (c.add (P l v)) ∧ Both B (a.sub (P l u)) (c.sub (P l v)) ∧
      Both B (b.add (Q l u)) (d.add (Q l v)) ∧ Both B (b.sub (Q l u)) (d.sub (Q l v))) := by
  rw [show 40+2*(1-e)=3-e+(3-e)+36 by omega]
  apply ((choose l hu true).both (choose l hv false)).seq
  intro B i t
  have re := row l (f:=true) (x:=u.x) (y:=u.y) (z:=v.x) (w:=v.y)
    (ax.1.up i) (ay.1.up i) t.1.1 t.2.1 (.inr ⟨t.1.2.2.1,t.2.2.2.1⟩)
  have im := row l (f:=false) (x:=u.z) (y:=u.w) (z:=v.z) (w:=v.w)
    (ax.2.up i) (ay.2.up i) t.1.2.1 t.2.2.1 (.inr ⟨t.1.2.2.2,t.2.2.2.2⟩)
  apply (re.both im).map
  intro C _ z
  have s := bothPair (u:=a) (v:=c) (p:=P l u) (q:=P l v) z.1.1 z.2.1
  exact ⟨s.1,s.2,bothPair (u:=b) (v:=d) (p:=Q l u) (q:=Q l v) z.1.2 z.2.2⟩

theorem mergePair (hr : 0 < r) (he : e ≤ 1) (hc : ok h)
    (a : Shape h j r F E (sums L M) (diffs L M))
    (b : Shape h j r G D (sums N O) (diffs N O))
    (u : RealOpen A (2*r) E) (v : RealOpen A (2*r) D)
    (p : PairOpen A r e false g L M) (q : PairOpen A r e true g N O)
    (f : Bool) :
    Build A (80*r-12-2*e) (fun B => PairOpen B (4*r) 0 f (!g) F G) := by
  let act := fun k (B : Ctx I R) =>
    Both B (F k) (G k) ∧ Both B (F (k+2*(4*r))) (G (k+2*(4*r))) ∧
    Both B (F (k+4*r)) (G (k+4*r)) ∧ Both B (F (k+3*(4*r))) (G (k+3*(4*r)))
  have bands : Build A ((2*r-1)*40+2*(1-e)) (fun B => ∀ k, 0 < k → k < 2*r → act k B) := by
    apply interior hr 2 40 act
    intro k x y
    have s := a.band k x y
    have t := b.band k x y
    unfold act
    rw [s.1,s.2.1,s.2.2.1,s.2.2.2,t.1,t.2.1,t.2.2.1,t.2.2.2,show 4*r=2*(2*r) by omega]
    exact pairBand (j k) (rateBound he) (u.2 _ x y) (v.2 _ x y) (stored p x y) (stored q x y)
  have z := tips u.1 v.1 p.1 q.1 hc f
  rw [show 80*r-12-2*e=26+((2*r-1)*40+2*(1-e)) by omega]
  apply (z.both bands).map
  intro B _ t
  unfold PairOpen
  rw [a.edgeEq,b.edgeEq]
  refine ⟨t.1.1,t.1.2.1,?_⟩
  apply cover (fun k => Both B (F k) (G k)) _ t.2
  · intro k y w
    rw [a.mirror k y,b.mirror k y]
    exact w.bar
  · rw [a.halfEq.1,a.halfEq.2,b.halfEq.1,b.halfEq.2]
    exact bothPair t.1.2.2.1 t.1.2.2.2

#print axioms mergePair
end ReflectFFT.Full

/-! ## Crossed real and imaginary lanes -/

namespace ReflectFFT.Full
open Lean.Grind FmaFFT FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {I R : Type} [CommRing R] [Scalars R] {A B C : Ctx I R}
variable {a b c d x y z w : W I R} {t s : R} {m n : Nat}
variable {r k e : Nat} {F G E D L M N O : Spec I R} {f g : Bool}
  {h : R} {j : Nat → Angle R}

def Cross (A : Ctx I R) (u v : Z I R) :=
  A (u.r ⊟ v.s) ∧ A (v.r ⊞ u.s) ∧ A (u.r ⊞ v.s) ∧ A (v.r ⊟ u.s)
omit [Scalars R] in
theorem Cross.bar {u v : Z I R} (h : Cross A u v) : Cross A u.bar v.bar := by
  simp only [Cross,Z.bar]
  rw [show u.r ⊟ ∼v.s = u.r ⊞ v.s by wire_eq,show v.r ⊞ ∼u.s = v.r ⊟ u.s by wire_eq,
    show u.r ⊞ ∼v.s = u.r ⊟ v.s by wire_eq,show v.r ⊟ ∼u.s = v.r ⊞ u.s by wire_eq]
  exact ⟨h.2.2.1,h.2.2.2,h.1,h.2.1⟩

omit [Scalars R] in
theorem crossPair {u v p q : Z I R}
    (x : Twin A u.r (∼v.s) p.r (∼q.s)) (y : Twin A v.r u.s q.r p.s) :
    Cross A (u.add p) (v.add q) ∧ Cross A (u.sub p) (v.sub q) := by
  simp only [Cross,Z.add,Z.sub]
  refine ⟨⟨?_,?_,?_,?_⟩,⟨?_,?_,?_,?_⟩⟩
  · refine Eq.mpr (congrArg A ?_) x.1.1; wire_eq
  · refine Eq.mpr (congrArg A ?_) y.1.1; wire_eq
  · refine Eq.mpr (congrArg A ?_) x.2.1; wire_eq
  · refine Eq.mpr (congrArg A ?_) y.2.1; wire_eq
  · refine Eq.mpr (congrArg A ?_) x.1.2; wire_eq
  · refine Eq.mpr (congrArg A ?_) y.1.2; wire_eq
  · refine Eq.mpr (congrArg A ?_) x.2.2; wire_eq
  · refine Eq.mpr (congrArg A ?_) y.2.2; wire_eq

def swap (o : Odd I R) : Odd I R := ⟨∼o.z,∼o.w,o.x,o.y⟩
theorem swapStored {o : Odd I R} (z : Stored A e o) : Stored A e (swap o) := by
  refine ⟨z.2.1,z.1.flip,?_⟩
  rcases z.2.2 with ⟨a,b,c⟩|⟨a,f,b,c⟩
  · exact .inl ⟨a,c.flip,b⟩
  · refine .inr ⟨a,f,?_,?_⟩
    · have u := c.negate
      rw [show ∼(∼o.y)=o.y by wire_eq] at u; exact u
    · change Half A f (∼(∼o.w)) o.x
      rw [show ∼(∼o.w)=o.w by wire_eq]; exact b

theorem crossBand {a b c d : Z I R} {u v : Odd I R} (l : Angle R) (he : e ≤ 1)
    (ax : Ax A a b) (ay : Ax A c d) (hu : Stored A e u) (hv : Stored A e v) :
    Build A (40+2*(1-e)) (fun B =>
      Cross B (a.add (P l u)) (c.add (P l v)) ∧ Cross B (a.sub (P l u)) (c.sub (P l v)) ∧
      Cross B (b.add (Q l u)) (d.add (Q l v)) ∧ Cross B (b.sub (Q l u)) (d.sub (Q l v))) := by
  rw [show 40+2*(1-e)=3-e+(3-e)+36 by omega]
  apply ((choose l hu true).both (choose l (swapStored hv) false)).seq
  intro B i t
  have re := row l (f:=true) (x:=u.x) (y:=u.y) (z:=∼v.z) (w:=∼v.w)
    (ax.1.up i) (ay.2.flip.up i) t.1.1 t.2.1 (.inr ⟨t.1.2.2.1,t.2.2.2.1⟩)
  have im := row l (f:=true) (x:=v.x) (y:=v.y) (z:=u.z) (w:=u.w)
    (ay.1.up i) (ax.2.up i) t.2.2.1 t.1.2.1 (.inr ⟨t.2.2.2.2,t.1.2.2.2⟩)
  apply (re.both im).map
  intro C _ z
  have rr := z.1
  unfold Row at rr
  rw [show rotP l (∼v.z) (∼v.w) = ∼(rotP l v.z v.w) by unfold rotP p; wire_eq,
      show rotQ l (∼v.z) (∼v.w) = ∼(rotQ l v.z v.w) by unfold rotQ q; wire_eq] at rr
  have s := crossPair (u:=a) (v:=c) (p:=P l u) (q:=P l v) rr.1 z.2.1
  exact ⟨s.1,s.2,crossPair (u:=b) (v:=d) (p:=Q l u) (q:=Q l v) rr.2 z.2.2⟩

theorem whole (ha : H A a) (hb : H A b) (hx : Sc A x)
    (hx' : H A c) (hy' : H A d) (ht : ok t) (p : x = t ⋆ c) (q : y = t ⋆ d) :
    Build A 7 (fun B => Twin B a b x y) := by
  apply ((addG ha hb.sc).both (subG hx' hy'.sc)).seq (n:=5)
  intro B l u
  have v : Neg B true x y := by
    refine ⟨?_,hx.up l⟩
    rw [p,q,show t ⋆ c ⊟ t ⋆ d = t ⋆ (c ⊟ d) by wire_eq]
    exact times ht (plain u.2)
  exact finish (f:=true) ⟨u.1,ha.sc.up l⟩ v

def Four (A : Ctx I R) (u v : Edge I R) :=
  A u.lo ∧ A v.lo ∧ A u.hi ∧ A v.hi ∧ Cross A ⟨u.re,u.im⟩ ⟨v.re,v.im⟩
theorem endsCross {a b u v p q : Edge I R}
    (i : Boundary A a) (l : Boundary A b) (w : Heads A f g u v) (z : Heads A f g p q)
    (hc : ok h) :
    Build A 30 (fun B => Four B (edge a u v) (edge b p q) ∧
      Twin B a.re (∼b.im) (h ⋆ u.hi) (∼(h ⋆ q.hi)) ∧
      Twin B b.re a.im (h ⋆ p.hi) (h ⋆ v.hi)) := by
  apply (((i.1.close.both l.1.close).both ((headClose w).both (headClose z)))).seq (n:=22)
  intro B m e
  have c := pmG (.inl e.1.1.1) e.2.1.1.1.sc
  have d := pmG (.inl e.1.2.1) e.2.2.1.1.sc
  have x := pmG (.inl e.1.1.2) e.2.2.2.1.sc
  have y := pmG (.inl e.1.2.2) e.2.1.2.1.sc
  have r := whole (y:=∼(h ⋆ q.hi)) (i.2.1.up m) (l.2.2.flip.up m) (times hc e.2.1.1.2.sc)
    e.2.1.1.2 e.2.2.2.2.flip hc rfl (by wire_eq)
  have s := whole (l.2.1.up m) (i.2.2.up m) (times hc e.2.2.1.2.sc)
    e.2.2.1.2 e.2.1.2.2 hc rfl rfl
  apply (((c.both d).both (x.both y)).both (r.both s)).map
  intro C _ u
  exact ⟨⟨u.1.1.1.1,u.1.1.2.1,u.1.1.1.2,u.1.1.2.2,
    u.1.2.1.2,u.1.2.2.1,u.1.2.1.1,u.1.2.2.2⟩,u.2⟩

def Complete (A : Ctx I R) (r : Nat) (F G : Spec I R) :=
  Four A (front r F) (front r G) ∧ ∀ k, 0 < k → k < 2*r → k ≠ r → Cross A (F k) (G k)

theorem mergeRoot (hr : 0 < r) (he : e ≤ 1) (hc : ok h)
    (a : Shape h j r F E (sums L M) (diffs L M))
    (b : Shape h j r G D (sums N O) (diffs N O))
    (u : RealOpen A (2*r) E) (v : RealOpen A (2*r) D)
    (p : PairOpen A r e false g L M) (q : PairOpen A r e false g N O)
    :
    Build A (80*r-8-2*e) (fun B => Complete B (4*r) F G) := by
  let act := fun k (B : Ctx I R) =>
    Cross B (F k) (G k) ∧ Cross B (F (k+2*(4*r))) (G (k+2*(4*r))) ∧
    Cross B (F (k+4*r)) (G (k+4*r)) ∧ Cross B (F (k+3*(4*r))) (G (k+3*(4*r)))
  have bands : Build A ((2*r-1)*40+2*(1-e)) (fun B => ∀ k, 0 < k → k < 2*r → act k B) := by
    apply interior hr 2 40 act
    intro k x y
    have s := a.band k x y
    have t := b.band k x y
    unfold act
    rw [s.1,s.2.1,s.2.2.1,s.2.2.2,t.1,t.2.1,t.2.2.1,t.2.2.2,show 4*r=2*(2*r) by omega]
    exact crossBand (j k) (rateBound he) (u.2 _ x y) (v.2 _ x y) (stored p x y) (stored q x y)
  have z := endsCross u.1 v.1 p.1 q.1 hc
  rw [show 80*r-8-2*e=30+((2*r-1)*40+2*(1-e)) by omega]
  apply (z.both bands).map
  intro B _ t
  unfold Complete
  rw [a.edgeEq,b.edgeEq]
  refine ⟨t.1.1,?_⟩
  apply cover (fun k => Cross B (F k) (G k)) _ t.2
  · intro k y w
    rw [a.mirror k y,b.mirror k y]
    exact w.bar
  · rw [a.halfEq.1,a.halfEq.2,b.halfEq.1,b.halfEq.2]
    exact crossPair t.1.2.1 t.1.2.2

#print axioms mergeRoot
end ReflectFFT.Full
