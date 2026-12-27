import Circuit
open Lean.Grind
namespace FmaFFT.Circuit
open Rotation Scalars
variable {R I : Type} [CommRing R] [Scalars R]
variable {A B : Ctx I R} {i : R} {D G : W I R} {e : Bool}

def Kept (A : Ctx I R) (i : R) (e : Bool) (D G : W I R) :=
  ∃ a b c d : W I R, (∀ j, D j = a j + i*b j) ∧ (∀ j, G j = c j + i*d j) ∧
    A (fun j => a j + c j) ∧ A (fun j => b j + d j) ∧
    A (if e then c else a) ∧ A (if e then d else b)

omit [Scalars R] in
theorem Kept.up (h : Kept A i e D G) (l : Inc A B) : Kept B i e D G := by
  obtain ⟨a,b,c,d,f,g,u,v,x,y⟩ := h
  exact ⟨a,b,c,d,f,g,l u,l v,l x,l y⟩

theorem oddPair {D' G' : W I R} (a : Ready A i D D') (b : Ready A i G G') :
    ∃ B, Run A 10 B ∧ Kept B i false D G ∧ Kept B i true D' G' := by
  obtain ⟨x,y,p,q⟩ := a
  obtain ⟨u,v,f,g⟩ := b
  obtain ⟨_,r,d,h,t,m⟩ := share x u
  obtain ⟨_,s,j,k,l,n⟩ := share y v
  obtain ⟨_,z,w,o⟩ := r.both s
  exact ⟨_,z,⟨x.lo,y.lo,u.lo,v.lo,p,f,w t,o l,w d,o j⟩,
    ⟨x.hi,y.hi,u.hi,v.hi,q,g,w m,o n,w h,o k⟩⟩

def Rot (A : Ctx I R) (i α β : R) (D G : W I R) :=
  Scaled A i (fun j => α*(D j+G j)+i*β*(D j-G j)) ∧
  Scaled A i (fun j => -β*(D j+G j)+i*α*(D j-G j))

theorem Rot.up {α β : R} (h : Rot A i α β D G) (l : Inc A B) : Rot B i α β D G :=
  ⟨h.1.up l,h.2.up l⟩

theorem dcAxis {a c : W I R} (ha : A a) (hb : A (fun j => a j+c j)) :
    ∃ B, Run A 1 B ∧ B (fun j => a j-c j) := by
  apply emit hb ha false two
  intro j; simp only [sign,Bool.false_eq_true,↓reduceIte]; grind

theorem dc (hi : i^2 = -1) (h : Kept A i false D G) :
    ∃ B, Run A 2 B ∧ Rot B i 1 0 D G := by
  obtain ⟨a,b,c,d,f,g,u,v,x,y⟩ := h
  obtain ⟨_,p,l⟩ := dcAxis (a:=a) (c:=c) x u
  obtain ⟨_,q,m⟩ := dcAxis (a:=b) (c:=d) y v
  obtain ⟨_,r,j,k⟩ := p.both q
  refine ⟨_,r,⟨_,_,plain (r.inc u),plain (r.inc v),?_⟩,
    ⟨_,_,(plain (k m)).flip,plain (j l),?_⟩⟩
  all_goals intro t; dsimp only; rw [f,g]; grind

theorem allowed (e : Bool) : ok (sign e : R) := by
  cases e
  · exact neg one
  · exact one

theorem rotate (hi : i^2 = -1) (a : Kept A i e D G)
    {h t s : R} (hh : ok h) (ht : ok t) (hs : ok s) (inv : s*t = 1) :
    ∃ B, Run A 5 B ∧ Rot B i h (h*t) D G := by
  obtain ⟨dr,di,gr,gi,hd,hg,ha,hb,hx,hy⟩ := a
  let w := fun j => (five e true t s).eval
    (inputs (dr j+gr j) (di j+gi j) (if e then gr j else dr j) (if e then gi j else di j))
  have hwire := fun j => wires e true t s (dr j+gr j) (di j+gi j)
    (if e then gr j else dr j) (if e then gi j else di j)
  have eok : ok (sign e : R) := allowed e
  obtain ⟨_,r,z⟩ := emit ha hb true (mul (neg eok) ht) (fun j => w j 4) (by
    intro j; dsimp only [w]; rw [(hwire j).1]; grind)
  obtain ⟨_,p,hp⟩ := emit z (r.inc hy) true (mul (mul two eok) ht) (fun j => w j 3) (by
    intro j; dsimp only [w]; rw [(hwire j).2.1,(hwire j).1]; split <;> simp_all only [sign, ↓reduceIte] <;> grind)
  have rp := r.seq p
  obtain ⟨_,q,hq⟩ := emit (p.inc z) (rp.inc hx) e (mul (mul (neg two) (allowed true)) eok)
    (fun j => w j 2) (by
      intro j; dsimp only [w]; rw [(hwire j).2.2.1,(hwire j).1]; cases e <;> grind)
  have rpq := rp.seq q
  obtain ⟨_,u,hu⟩ := emit (q.inc hp) (rpq.inc ha) true
    (mul (neg (allowed true)) (add one (mul ht ht))) (fun j => w j 1) (by
      intro j; dsimp only [w]; rw [(hwire j).2.2.2.1,(hwire j).2.1]; unfold sign; grind)
  obtain ⟨_,v,hv⟩ := emit (u.inc hq) ((rpq.seq u).inc hb) true (add ht hs)
    (fun j => w j 0) (by
      intro j; dsimp only [w]; rw [(hwire j).2.2.2.2,(hwire j).2.2.1]; unfold sign; grind)
  refine ⟨_,(rpq.seq u).seq v,⟨fun j => h*w j 3, fun j => h*t*w j 0,
    ⟨_,_,v.inc (u.inc (q.inc hp)),hh,fun _ => rfl⟩,⟨_,_,hv,mul hh ht,fun _ => rfl⟩,?_⟩,
    ⟨fun j => h*s*w j 1,fun j => h*w j 2,⟨_,_,v.inc hu,mul hh hs,fun _ => rfl⟩,
    ⟨_,_,v.inc (u.inc hq),hh,fun _ => rfl⟩,?_⟩⟩
  · intro j; dsimp only; rw [hd,hg]; exact (complexRotation e true h t s i (dr j) (di j) (gr j) (gi j) inv hi).1.symm
  · intro j; dsimp only; rw [hd,hg]; exact (complexRotation e true h t s i (dr j) (di j) (gr j) (gi j) inv hi).2.symm

#print axioms rotate
end FmaFFT.Circuit
