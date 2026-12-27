import Join
namespace FmaFFT.Circuit
open Lean.Grind Scalars
variable {I R : Type} [CommRing R] [Scalars R]
variable {A B : Ctx I R} {i : R} {r : Nat}

def Frame (A : Ctx I R) (i : R) (r : Nat) (X : Nat → W I R) :=
  ∀ k, k < r → Ready A i (X k) (X (k+r))

variable {E D G X : Nat → W I R}
theorem Frame.up (h : Frame A i r X) (l : Inc A B) : Frame B i r X :=
  fun j k => (h j k).up l

theorem expand (h : Frame A i r X) :
    ∃ B, Run A (r*4) B ∧ ∀ k, k < 2*r → Have B i (X k) := by
  obtain ⟨_,p,u⟩ := batch (m:=r) (n:=4)
    (fun j C => Have C i (X j) ∧ Have C i (X (j+r)))
    (fun _ _ _ l v => ⟨v.1.up l,v.2.up l⟩) (fun j k => finish (h j k))
  refine ⟨_,p, fun k hk => ?_⟩
  by_cases e : k < r
  · exact (u k e).1
  · rw [show k = k-r+r by omega]
    exact (u (k-r) (by omega)).2

theorem collect (a : Frame A i r D) (b : Frame A i r G) :
    ∃ B, Run A (r*10) B ∧ ∀ k, k < 2*r → Kept B i (decide (r ≤ k)) (D k) (G k) := by
  obtain ⟨_,p,u⟩ := batch (m:=r) (n:=10)
    (fun j C => Kept C i false (D j) (G j) ∧ Kept C i true (D (j+r)) (G (j+r)))
    (fun _ _ _ l v => ⟨v.1.up l,v.2.up l⟩) (fun j k => oddPair (a j k) (b j k))
  refine ⟨_,p, fun k hk => ?_⟩
  by_cases e : r ≤ k
  · rw [decide_eq_true e, show k = k-r+r by omega]
    exact (u (k-r) (by omega)).2
  · rw [decide_eq_false e]
    exact (u k (by omega)).1

def Angles (a b : Nat → R) (r : Nat) :=
  a 0 = 1 ∧ b 0 = 0 ∧ ∀ k, 0 < k → k < r →
    ∃ t s, ok (a k) ∧ ok t ∧ ok s ∧ s*t=1 ∧ b k = a k*t

theorem turns {a b : Nat → R} (hi : i^2 = -1) (hr : 0 < r)
    (angles : Angles a b (2*r))
    (h : ∀ k, k < 2*r → Kept A i (decide (r ≤ k)) (D k) (G k)) :
    ∃ B, Run A (2+(2*r-1)*5) B ∧ ∀ k, k < 2*r → Rot B i (a k) (b k) (D k) (G k) := by
  have z := h 0 (by omega)
  rw [decide_eq_false (by omega : ¬r ≤ 0)] at z
  obtain ⟨_,p,u⟩ := dc hi z
  obtain ⟨_,q,v⟩ := batch (m:=2*r-1) (n:=5) (A:=A)
    (fun j C => Rot C i (a (j+1)) (b (j+1)) (D (j+1)) (G (j+1)))
    (fun _ _ _ l w => w.up l) (by
      intro j hj
      obtain ⟨t,s,ha,ht,hs,inv,e⟩ := angles.2.2 (j+1) (by omega) (by omega)
      rw [e]
      exact rotate hi (h (j+1) (by omega)) ha ht hs inv)
  obtain ⟨_,r',l,k⟩ := p.both q
  refine ⟨_,r',?_⟩
  rintro (_|j) hj
  · rw [angles.1,angles.2.1]; exact u.up l
  · exact (v j (by omega)).up k

def FT (n : Nat) (x : Nat → W I R) (w : R) (k : Nat) : W I R :=
  fun j => bin n (fun l => x l j) w k

def ev (x : Nat → W I R) (j : Nat) := x (2*j)
def left (x : Nat → W I R) (j : Nat) := x (4*j+1)
def right (x : Nat → W I R) (r j : Nat) :=
  x (4*(if j = 0 then r-1 else j-1)+3)

theorem assemble {w : R} {a b : Nat → R} {x : Nat → W I R}
    (hi : i^2 = -1) (hr : 0 < r) (hw : w^r = i)
    (ph : ∀ j, j < r → w^j = a j + i*b j)
    (un : ∀ j, j < r → (a j)^2+(b j)^2 = 1)
    (even : ∀ k, k < 2*r → Have A i (FT (2*r) (ev x) (w^2) k))
    (rot : ∀ k, k < r → Rot A i (a k) (b k)
      (FT r (left x) (w^4) k) (FT r (right x r) (w^4) k)) :
    Frame A i (2*r) (FT (4*r) x w) := by
  intro k hk
  have eqs := fun j hj u => fourBins (fun l => x l u) r j hr w i (a j) (b j)
    hi hw (ph j hj) (un j hj)
  by_cases h : k < r
  · exact butterfly (even k hk) (rot k h).1 (fun u => (eqs k h u).1)
      (fun u => (eqs k h u).2.2.1)
  · let j := k-r
    have hj : j < r := by unfold j; omega
    have e : k = j+r := by unfold j; omega
    rw [e,show j+r+2*r = j+3*r by omega]
    exact butterfly (even (j+r) (by omega)) (rot j hj).2
      (fun u => (eqs j hj u).2.1) (fun u => (eqs j hj u).2.2.2)

theorem timesI {z : W I R} (hi : i^2 = -1) (a : Have A i z) :
    Scaled A i (fun j => i*z j) := by
  obtain ⟨u,v,h,k,l⟩ := a
  refine ⟨_,_,(plain k).flip,plain h,?_⟩
  intro j; dsimp only; rw [l]; grind

theorem four {x : Nat → W I R} (hi : i^2 = -1) (a : ∀ j, j < 4 → Have A i (x j)) :
    ∃ B, Run A 8 B ∧ Frame B i 2 (FT 4 x i) := by
  let sum := fun k j => x k j + x (k+2) j
  let sub := fun k j => x k j - x (k+2) j
  have b (k : Nat) (h : k < 2) : Ready A i (sum k) (sub k) :=
    butterfly (a k (by omega)) (a (k+2) (by omega)).scale (fun _ => rfl) (fun _ => rfl)
  obtain ⟨_,u,g,h⟩ := finish (b 0 (by decide))
  obtain ⟨_,v,f,l⟩ := finish (b 1 (by decide))
  obtain ⟨_,p,y,z⟩ := u.both v
  have e := fun j => baseFour (fun k => x k j) i hi
  refine ⟨_,p,?_⟩
  rintro (_|_|k) hk
  · exact butterfly (g.up y) (f.up z).scale (fun j => (e j).1) (fun j => (e j).2.2.1)
  · exact butterfly (h.up y) (timesI hi (l.up z)) (fun j => (e j).2.1) (fun j => (e j).2.2.2)
  · omega

#print axioms assemble
end FmaFFT.Circuit
