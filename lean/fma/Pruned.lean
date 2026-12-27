import Witness
import Reflect

namespace ReflectFFT
open Lean.Grind FmaFFT.Circuit FmaFFT.Rotation FmaFFT.Circuit.Scalars
variable {R I : Type} [CommRing R] [Scalars R] {A : Ctx I R}
variable {x y z w : W I R} {t s : R}

def first (t : R) (x y : W I R) := fun j => x j + t*y j
def second (t : R) (z w : W I R) := fun j => w j - t*z j
def leftOut (e t : R) (x y z w : W I R) :=
  fun j => x j + t*y j + e*(z j + t*w j)
def rightOut (e t : R) (x y z w : W I R) :=
  fun j => y j - t*x j + e*(w j - t*z j)

-- Either diagonal suffices. Neither missing rotation output is read.
theorem pruned (hp : A (first t x y)) (hr : A (second t z w))
    (live : (Sc A x ∧ Sc A z) ∨ (Sc A y ∧ Sc A w))
    (ht : ok t) (hs : ok s) (inv : s*t = 1) (plus : Bool) :
    ∃ B, Run A 3 B ∧ B (leftOut (sign plus) t x y z w) ∧
      Sc B (rightOut (sign plus) t x y z w) := by
  let e : R := sign plus
  have he : ok e := by cases plus; exact neg one; exact one
  rcases live with ⟨hx,hz⟩ | ⟨hy,hw⟩
  · obtain ⟨_,d,hd⟩ := gate hp (plain hr) (mul he ht)
    obtain ⟨_,a,ha⟩ := gate hd (hz.up d.inc) (mul he (add one (mul ht ht)))
    obtain ⟨_,b,hb⟩ := gate hd (hx.up d.inc) (neg (add one (mul ht ht)))
    obtain ⟨_,r,l,k⟩ := a.both b
    refine ⟨_,d.seq r,?_,_,s,k hb,hs,?_⟩
    · refine Eq.mpr (congrArg _ ?_) (l ha)
      funext j; unfold first second leftOut; dsimp [e]; grind
    · intro j; unfold first second rightOut; dsimp [e]; grind
  · obtain ⟨_,d,hd⟩ := gate hp (plain hr) (mul (neg he) hs)
    obtain ⟨_,a,ha⟩ := gate hd (hw.up d.inc) (mul he (add ht hs))
    obtain ⟨_,b,hb⟩ := gate hd (hy.up d.inc) (neg (add ht hs))
    obtain ⟨_,r,l,k⟩ := a.both b
    refine ⟨_,d.seq r,?_,_,-t,k hb,neg ht,?_⟩
    · refine Eq.mpr (congrArg _ ?_) (l ha)
      funext j; unfold first second leftOut; dsimp [e]; grind
    · intro j; unfold first second rightOut; dsimp [e]; grind

-- Both final butterflies, including scale absorption. No scaled output escapes.
theorem consumed {u v : W I R} {a b : R}
    (hx : A x) (hy : A y) (hz : A z) (hw : A w) (hu : A u) (hv : A v)
    (ht : ok t) (hs : ok s) (inv : s*t = 1) (ha : ok a) (hb : ok b) (plus : Bool) :
    let p := leftOut (sign plus) t x y z w
    let q := rightOut (sign plus) t x y z w
    ∃ B, Run A 9 B ∧ B (fun j => u j + a*p j) ∧ B (fun j => u j - a*p j) ∧
      B (fun j => v j + b*q j) ∧ B (fun j => v j - b*q j) := by
  obtain ⟨_,f,hp⟩ := gate hx (plain hy) ht
  obtain ⟨_,g,hr⟩ := gate hw (plain hz) (neg ht)
  rw [show (fun j => w j + -t*z j) = second t z w by funext; unfold second; grind] at hr
  obtain ⟨_,r,l,k⟩ := f.both g
  obtain ⟨_,d,hp',hq⟩ := pruned (x:=x) (y:=y) (l hp) (k hr)
    (.inl ⟨plain (r.inc hx),plain (r.inc hz)⟩) ht hs inv plus
  have liftScale {C : Ctx I R} {q : W I R} {c : R} (hc : ok c) (h : Sc C q) :
      Sc C (fun j => c*q j) := by
    obtain ⟨z,m,hz,hm,h⟩ := h
    exact ⟨z,c*m,hz,mul hc hm,by intro j; dsimp; rw [h]; grind⟩
  obtain ⟨_,p,h1,h2⟩ := pm ((r.seq d).inc hu) (liftScale ha (plain hp'))
  obtain ⟨_,q,h3,h4⟩ := pm ((r.seq d).inc hv) (liftScale hb hq)
  obtain ⟨_,m,i,j⟩ := p.both q
  exact ⟨_,(r.seq d).seq m,i h1,i h2,j h3,j h4⟩

#print axioms pruned
#print axioms consumed

-- The two retained wires are p=a+b and q=x-y. The latter may carry
-- a scale. Neither a-b nor x+y needs to exist in the input context.
theorem linked {a b : W I R} {c : R}
    (hp : A (fun j => a j+b j)) (hq : Sc A (fun j => x j-y j))
    (live : (Sc A a ∧ Sc A x) ∨ (Sc A b ∧ Sc A y)) (hc : ok c) :
    ∃ B, Run A 3 B ∧ B (fun j => a j+b j+c*(x j+y j)) ∧
      B (fun j => a j-b j+c*(x j-y j)) := by
  rcases live with ⟨ha,hx⟩ | ⟨hb,hy⟩
  · obtain ⟨_,d,hd⟩ := gate hp hq (neg hc)
    obtain ⟨_,u,hu⟩ := gate hd (hx.up d.inc) (mul two hc)
    -- The second accumulator needs a negative sign.
    obtain ⟨w,e,hw,he,eq⟩ := ha
    obtain ⟨_,v',hv'⟩ := emit hd (d.inc hw) false (mul two he)
      (fun j => a j-b j+c*(x j-y j)) (by
        intro j; simp only [sign]; rw [eq]; grind)
    obtain ⟨_,r,l,k⟩ := u.both v'
    refine ⟨_,d.seq r,?_,k hv'⟩
    refine Eq.mpr (congrArg _ ?_) (l hu)
    funext j; grind
  · obtain ⟨_,d,hd⟩ := gate hp hq hc
    obtain ⟨_,u,hu⟩ := gate hd (hy.up d.inc) (mul two hc)
    obtain ⟨_,v,hv⟩ := gate hd (hb.up d.inc) (neg two)
    obtain ⟨_,r,l,k⟩ := u.both v
    refine ⟨_,d.seq r,?_,?_⟩
    · refine Eq.mpr (congrArg _ ?_) (l hu); funext j; grind
    · refine Eq.mpr (congrArg _ ?_) (k hv); funext j; grind

theorem closeLink {a b : W I R} {c : R}
    (hp : A (fun j => a j+b j)) (hq : Sc A (fun j => x j-y j))
    (live : (Sc A a ∧ Sc A x) ∨ (Sc A b ∧ Sc A y)) (hc : ok c) :
    ∃ B, Run A 5 B ∧ B (fun j => a j+b j+c*(x j+y j)) ∧
      B (fun j => a j-b j+c*(x j-y j)) ∧ B (fun j => a j+b j-c*(x j+y j)) ∧
      B (fun j => a j-b j-c*(x j-y j)) := by
  obtain ⟨_,r,hu,hv⟩ := linked hp hq live hc
  obtain ⟨_,u,pu⟩ := emit hu (r.inc hp) false two (fun j => a j+b j-c*(x j+y j))
    (by intro j; simp only [sign]; grind)
  obtain ⟨_,v,pv⟩ := gate hv (hq.up r.inc) (neg (mul two hc))
  obtain ⟨_,g,l,k⟩ := u.both v
  refine ⟨_,r.seq g,g.inc hu,g.inc hv,l pu,?_⟩
  refine Eq.mpr (congrArg _ ?_) (k pv); funext j; grind

-- Two consecutive links. The second one consumes a scaled port from
-- the first. All four outputs are unscaled, with no free final multiply.
theorem cascade {c : R} (hx : A x) (hy : A y) (hz : A z) (hw : A w)
    (ht : ok t) (hs : ok s) (inv : s*t = 1) (hc : ok c) (plus : Bool) :
    let e : R := sign plus
    let p := first t x y
    let u := fun j => e*(z j+t*w j)
    let v := fun j => e*second t z w j
    let q := fun j => y j-t*x j
    ∃ B, Run A 10 B ∧ B (fun j => p j+u j+c*(v j-q j)) ∧
      B (fun j => p j-u j+c*(v j+q j)) ∧ B (fun j => p j+u j-c*(v j-q j)) ∧
      B (fun j => p j-u j-c*(v j+q j)) := by
  let e : R := sign plus
  have he : ok e := by cases plus; exact neg one; exact one
  obtain ⟨_,f,hp⟩ := gate hx (plain hy) ht
  obtain ⟨_,g,hr⟩ := gate hw (plain hz) (neg ht)
  rw [show (fun j => w j + -t*z j) = second t z w by funext; unfold second; grind] at hr
  obtain ⟨_,r,l,k⟩ := f.both g
  obtain ⟨C,d,hp',hq⟩ := pruned (x:=x) (y:=y) (l hp) (k hr)
    (.inl ⟨plain (r.inc hx),plain (r.inc hz)⟩) ht hs inv plus
  let v := fun j => e*second t z w j
  let q := fun j => y j-t*x j
  have hv : Sc C v := ⟨_,e,d.inc (k hr),he,fun _ => rfl⟩
  have hs' : Sc C (fun j => v j - -q j) := by
    rw [show (fun j => v j - -q j) = rightOut (sign plus) t x y z w by
      funext; simp only [v,q,e,second,rightOut]; grind]
    exact hq
  obtain ⟨B,m,h1,h2,h3,h4⟩ := closeLink (a:=first t x y)
    (b:=fun j => e*(z j+t*w j)) (x:=v) (y:=fun j => -q j)
    hp' hs' (.inl ⟨plain (d.inc (l hp)),hv⟩) hc
  refine ⟨B,(r.seq d).seq m,?_,?_,?_,?_⟩
  · refine Eq.mpr (congrArg B ?_) h1; funext; dsimp [v,q,e]; grind
  · refine Eq.mpr (congrArg B ?_) h2; funext; dsimp [v,q,e]; grind
  · refine Eq.mpr (congrArg B ?_) h3; funext; dsimp [v,q,e]; grind
  · refine Eq.mpr (congrArg B ?_) h4; funext; dsimp [v,q,e]; grind

#print axioms cascade
end ReflectFFT
