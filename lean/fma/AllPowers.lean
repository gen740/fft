import ReflectCircuit

/-! ## Derivation of the scalar coefficients -/

namespace ReflectFFT.Full
open Lean.Grind FmaFFT FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {I R : Type} [CommRing R] [Scalars R] {A B C : Ctx I R}
variable {a b c d x y z w : W I R} {t s : R} {m n : Nat}

-- Algebraic interface to the usual complex dyadic roots. There is no
-- hypothesis about angles, admissibility of tangents, or any circuit.
structure Circle (R : Type) [CommRing R] [Scalars R] where
  i : R
  ii : i*i = -1
  distinct : (-1:R) ≠ 1
  half : R
  realHalf : ok half
  twice : 2*half = 1
  recip : ∀ a : R, ok a → a ≠ 0 → ∃ b, ok b ∧ b*a = 1
  star : R → R
  real : ∀ a, star a = a → ok a
  fixed : ∀ a, ok a → star a = a
  plus : ∀ a b, star (a+b) = star a + star b
  times : ∀ a b, star (a*b) = star a * star b
  twiceStar : ∀ a, star (star a) = a
  w : Nat → R
  start : w 0 = i
  square : ∀ m, w (m+1)^2 = w m
  unit : ∀ m, w m * star (w m) = 1

namespace Circle
variable (D : Circle R)
theorem starI : D.star D.i = -D.i := by
  have p := D.unit 0
  rw [D.start] at p
  have := D.ii
  grind

theorem minus (x y : R) : D.star (x-y) = D.star x - D.star y := by
  have p := D.plus (x-y) y
  rw [show x-y+y=x by grind] at p; grind

theorem power (z : R) (n : Nat) : D.star (z^n) = D.star z ^ n := by
  induction n with
  | zero => simp only [Semiring.pow_zero,D.fixed 1 one]
  | succ n ih => rw [Semiring.pow_succ,D.times,ih,Semiring.pow_succ]

omit [Scalars R] in
private theorem sq (z : R) (k : Nat) : (z^2)^k = (z^k)^2 := by
  induction k with
  | zero => simp only [Semiring.pow_zero]; grind
  | succ k ih => rw [Semiring.pow_succ,ih,Semiring.pow_succ]; grind

omit [Scalars R] in
private theorem pow2 (z : R) (k : Nat) : z^(2*k) = (z^k)^2 := by
  rw [show 2*k=k+k by omega,Semiring.pow_add]; grind

theorem descend (m n : Nat) : D.w (m+n) ^ (2^n) = D.w m := by
  induction n with
  | zero => rw [Nat.pow_zero,Semiring.pow_one,Nat.add_zero]
  | succ n ih =>
    rw [Nat.pow_succ,Nat.mul_comm,pow2,←sq,Nat.add_succ,D.square,ih]

-- A half turn implies exact order for a power of two.
omit [Scalars R] in
theorem order (distinct : (-1:R) ≠ 1) (d : Nat) (z : R) (h : z^(2^d) = -1)
    (k : Nat) (a : 0 < k) (b : k < 2*2^d) : z^k ≠ 1 := by
  induction d generalizing z k with
  | zero =>
    have e : k = 2^0 := by rw [Nat.pow_zero] at b ⊢; omega
    rw [e,h]; exact distinct
  | succ d ih =>
    intro p
    have q : (z^2)^(2^d) = -1 := by rw [sq,←pow2,Nat.mul_comm,←Nat.pow_succ,h]
    have u : (z^2)^k = 1 := by rw [sq,p]; grind
    by_cases l : k < 2^(d+1)
    · exact ih _ q _ a (by rw [Nat.pow_succ] at l; omega) u
    by_cases m : k = 2^(d+1)
    · exact distinct (h.symm.trans (m ▸ p))
    have c := ih _ q (k-2^(d+1)) (by omega) (by rw [Nat.pow_succ] at b ⊢; omega)
    apply c
    have r : (z^2)^(2^(d+1)) = 1 := by rw [sq,h]; grind
    rw [show k=k-2^(d+1)+2^(d+1) by omega,Semiring.pow_add,r,Semiring.mul_one] at u
    exact u

theorem proper (m k : Nat) (a : 0 < k) (b : k < 2^(m+1)) :
    (D.w (m+2)^k)^2 ≠ 1 ∧ (D.w (m+2)^k)^2 ≠ -1 := by
  have q : D.w (m+2)^(2^(m+2)) = D.i := by simpa [D.start] using D.descend 0 (m+2)
  have h : D.w (m+2)^(2^(m+3)) = -1 := by
    rw [Nat.pow_succ,Nat.mul_comm,pow2,q]; have := D.ii; grind
  have r := order D.distinct _ _ h (2*(2*k)) (by omega) (by simp only [Nat.pow_succ] at *; omega)
  rw [pow2,pow2] at r
  constructor <;> intro p <;> rw [p] at r <;> grind

def re (z : R) := D.half * (z+D.star z)
def im (z : R) := D.half * (D.i * (D.star z-z))

theorem realRe (z : R) : ok (D.re z) := by
  apply mul D.realHalf
  apply D.real
  rw [D.plus,D.twiceStar]; grind
theorem realIm (z : R) : ok (D.im z) := by
  apply mul D.realHalf
  apply D.real
  rw [D.times,D.minus,D.starI,D.twiceStar]; grind

theorem parts (z : R) : z = D.re z+D.i*D.im z ∧ D.star z = D.re z-D.i*D.im z := by
  have := D.twice; have := D.ii; unfold re im; constructor <;> grind

theorem angleExists (m k : Nat) (a : 0 < k) (b : k < 2^(m+1)) :
    ∃ g : Angle R, D.w (m+2)^k = g.h+D.i*(g.h*g.t) ∧
      D.star (D.w (m+2))^k = g.h-D.i*(g.h*g.t) := by
  let z := D.w (m+2)^k
  have uv : z*D.star z=1 := by
    unfold z
    rw [D.power]
    clear a b
    induction k with
    | zero => simp only [Semiring.pow_zero,Semiring.mul_one]
    | succ k ih =>
      rw [Semiring.pow_succ,Semiring.pow_succ]
      have := D.unit (m+2); grind
  have p := D.parts z
  have ne := D.proper m k a b
  change z^2 ≠ 1 ∧ z^2 ≠ -1 at ne
  have hr : D.re z ≠ 0 := by intro h; apply ne.2; grind
  have hi : D.im z ≠ 0 := by intro h; apply ne.1; grind
  obtain ⟨x,hx,u⟩ := D.recip _ (D.realRe z) hr
  obtain ⟨y,hy,v⟩ := D.recip _ (D.realIm z) hi
  refine ⟨⟨D.re z,x*D.im z,y*D.re z,D.realRe z,mul hx (D.realIm z),mul hy (D.realRe z),
    by grind⟩,?_⟩
  rw [←D.power]
  change z = D.re z + D.i*(D.re z*(x*D.im z)) ∧ D.star z = D.re z-D.i*(D.re z*(x*D.im z))
  rw [show D.re z*(x*D.im z) = D.im z by grind]
  exact p

theorem eighthRoot :
    let h := D.re (D.w 1)
    D.w 1 = h+D.i*h ∧ D.star (D.w 1) = h-D.i*h ∧ 2*h*h = 1 := by
  have a : D.w 1 ^ 2 = D.i := (D.square 0).trans D.start
  have b := D.unit 1
  have c := D.ii
  have d : D.i*D.star (D.w 1) = D.w 1 := by
    rw [←a]; grind
  have e : D.star (D.w 1) = -D.i*D.w 1 := by rw [←d]; grind
  have p : D.im (D.w 1) = D.re (D.w 1) := by unfold im re; rw [e]; grind
  have z := D.parts (D.w 1)
  rw [p] at z
  refine ⟨z.1,z.2,?_⟩
  rw [z.2,z.1] at b
  grind

noncomputable def angle (m k : Nat) : Angle R :=
  if h : 0 < k ∧ k < 2^(m+1) then Classical.choose (D.angleExists m k h.1 h.2)
  else ⟨1,1,1,one,one,one,Semiring.one_mul _⟩

noncomputable def roots : Roots R where
  i := D.i
  half := D.half
  h := D.re (D.w 1)
  ii := D.ii
  div := D.twice
  hh := D.eighthRoot.2.2
  hc := D.realRe _
  w := D.w
  v := fun m => D.star (D.w m)
  inv := D.unit
  quarter := by intro m; simpa [D.start] using D.descend 0 m
  back := by
    intro m
    rw [←D.power,show D.w m ^ (2^m) = D.i by simpa [D.start] using D.descend 0 m,D.starI]
  square := D.square
  squareV := by intro m; rw [←D.power,D.square]
  eighth := by intro m; rw [Nat.add_comm m 1,D.descend]; exact D.eighthRoot.1
  eighthV := by
    intro m
    rw [←D.power,Nat.add_comm m 1,D.descend]
    exact D.eighthRoot.2.1
  angle := D.angle
  phase := by
    intro m k a b
    dsimp only
    rw [angle,dite_eq_left (show 0 < k ∧ k < 2^(m+1) from ⟨a,b⟩)]
    exact Classical.choose_spec (D.angleExists m k a b)

theorem dft (m : Nat) (hm : 3 ≤ m) :
    ∃ (cost : Nat) (B : Ctx (Samples R) R),
      Run (initial R (2^m)) cost B ∧
      (∀ k, k < 2^m → Have B D.i (FT (2^m) (signal D.i) (D.w (m-2)) k)) ∧
      72 * (cost : Int) =
        (168 * (m : Int) - 145) * 2^m + 504 - 8 * (-1 : Int)^m :=
  reflectCircuit D.roots m hm

#print axioms dft
end Circle
end ReflectFFT.Full

/-! ## All lengths and both output coordinates -/

namespace ReflectFFT.Full
open Lean.Grind FmaFFT FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {I R : Type} [CommRing R] [Scalars R] {A B C : Ctx I R}
variable {a b c d x y z w : W I R} {t s : R} {m n : Nat}

namespace Circle
variable (D : Circle R)

def root : Nat → R
  | 0 => 1
  | 1 => -1
  | k+2 => D.w k

def count : Nat → Nat
  | 0 => 0
  | 1 => 4
  | k+2 => complexCost (k+2)

private theorem inputPair {k n : Nat} (h : k < n) :
    Have (initial R n) D.i (signal D.i k) :=
  ⟨_,_,⟨k,h,.inl rfl⟩,⟨k,h,.inr rfl⟩,fun _ => rfl⟩

theorem construct (m : Nat) :
    ∃ B, Run (initial R (2^m)) (count m) B ∧
      ∀ k, k < 2^m → Have B D.i (FT (2^m) (signal D.i) (D.root m) k) := by
  match m with
  | 0 =>
    refine ⟨_,.nil,?_⟩
    intro k h
    have : k = 0 := by rw [Nat.pow_zero] at h; omega
    subst k
    rw [show FT (2^0) (signal D.i) (D.root 0) 0 = signal D.i 0 by
      funext; simp only [FT,bin,evalAt,Semiring.pow_zero]; grind]
    exact D.inputPair (by decide)
  | 1 =>
    have e : Ready (initial R 2) D.i (FT 2 (signal D.i) (-1) 0) (FT 2 (signal D.i) (-1) 1) :=
      butterfly (D.inputPair (by decide : 0<2)) (D.inputPair (by decide : 1<2)).scale
        (fun j => (twoBins (fun l => signal D.i l j)).1)
        (fun j => (twoBins (fun l => signal D.i l j)).2)
    obtain ⟨_,r,u,v⟩ := FmaFFT.Circuit.finish e
    refine ⟨_,r,?_⟩
    intro k hk
    have : k=0 ∨ k=1 := by change k < 2 at hk; omega
    rcases this with rfl|rfl
    · exact u
    · exact v
  | 2 =>
    have hi : D.i^2 = -1 := by have := D.ii; grind
    obtain ⟨_,p,q⟩ := four (A:=initial R 4) (x:=signal D.i) hi (fun _ h => D.inputPair h)
    obtain ⟨_,u,v⟩ := expand q
    rw [root,D.start]
    exact ⟨_,p.seq u,v⟩
  | j+3 => exact atCost D.roots (j+3) (by omega)

theorem coordinates {a b : R} (ha : ok a) (hb : ok b) :
    D.re (a+D.i*b) = a ∧ D.im (a+D.i*b) = b := by
  unfold re im
  rw [D.plus,D.times,D.fixed a ha,D.fixed b hb,D.starI]
  have := D.ii
  have := D.twice
  constructor <;> grind

-- Quantifier order matters. The single circuit and the two wire choices
-- per bin are independent of every data sample.
theorem allPowers (m : Nat) :
    ∃ (cost : Nat) (B : Ctx (Samples R) R),
      Run (initial R (2^m)) cost B ∧ cost = count m ∧
      (3 ≤ m → 72*(cost : Int) =
        (168*(m : Int)-145)*2^m + 504 - 8*(-1 : Int)^m) ∧
      ∀ k, k < 2^m → ∃ a b, B a ∧ B b ∧
        ∀ v : Samples R, (∀ j, j < 2^m → ok (v j).1 ∧ ok (v j).2) →
          let z := bin (2^m) (fun j => (v j).1 + D.i*(v j).2) (D.root m) k
          a v = D.re z ∧ b v = D.im z := by
  obtain ⟨B,r,h⟩ := D.construct m
  refine ⟨_,B,r,rfl,?_,?_⟩
  · intro hm
    obtain ⟨j,rfl⟩ : ∃ j, m=j+3 := ⟨m-3,by omega⟩
    exact sevenThirds _ hm
  intro k hk
  obtain ⟨a,b,u,w,e⟩ := h k hk
  refine ⟨a,b,u,w,?_⟩
  intro v hv
  have p := scalarRun r v hv
  change a v = D.re (FT (2^m) (signal D.i) (D.root m) k v) ∧
    b v = D.im (FT (2^m) (signal D.i) (D.root m) k v)
  rw [e]
  have z := D.coordinates (p _ u) (p _ w)
  exact ⟨z.1.symm,z.2.symm⟩

#print axioms allPowers
end Circle
end ReflectFFT.Full
