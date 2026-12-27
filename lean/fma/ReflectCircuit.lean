import EightPorts
import Eight

/-! ## Simultaneous induction on open circuits -/

namespace ReflectFFT.Full
open Lean.Grind FmaFFT FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {I R : Type} [CommRing R] [Scalars R] {A B C : Ctx I R}
variable {a b c d x y z w : W I R} {t s : R} {m n : Nat}

-- k denotes log2(N)-2. Only the paired 8-point seed has a closed middle.
def extra (k : Nat) := if k = 1 then 1 else 0
theorem small (k : Nat) : extra k ≤ 1 := by unfold extra; split <;> decide
-- True selects equal sides of the two DC pairs, false selects opposite
-- sides. The caller chooses the first side at every recursive call.
def mode : Nat → Bool
  | 0 | 1 => true
  | m+2 => !mode m

structure Work where
  single : Nat
  paired : Nat

def work : Nat → Work
  | 0 => ⟨4,13⟩
  | 1 => ⟨13,44⟩
  | k+2 =>
    let z := (work (k+1)).single + (work k).paired
    ⟨z + (16*2^k-3-extra k), z+z+(80*2^k-12-2*extra k)⟩

def Matches (k : Nat) :=
  (work k).single + (4*2^k-2) = (layer k).real.cost ∧
  (work k).paired + (4-2*extra k) = (layer k).pair.cost

theorem matchesCost (k : Nat) : Matches k := by
  suffices Matches k ∧ Matches (k+1) from this.1
  induction k with
  | zero => unfold Matches; decide
  | succ k ih =>
    refine ⟨ih.2,?_⟩
    have x := valid k
    have y := valid (k+1)
    have z := Nat.two_pow_pos k
    unfold Matches at *
    rw [work,layer]
    simp only [Good,Stock.valid,Stock.cost,extend,combine,extra,Nat.pow_succ] at *
    simp only [show k+1+1 ≠ 1 by omega,↓reduceIte]
    by_cases h : k = 1 <;> simp only [h,↓reduceIte] at * <;> omega

theorem rootCost (k : Nat) :
    let z := (work (k+1)).single + (work k).paired
    z+z+(80*2^k-8-2*extra k) = complexCost (k+4) := by
  have h := (matchesCost (k+2)).2
  rw [work] at h
  have p := Nat.two_pow_pos k
  have q := small k
  change _ = ReflectFFT.T k
  rw [(collapse k).1]
  have e : extra (k+2) = 0 := by simp [extra]
  rw [e] at h
  dsimp only at *
  omega

variable (T : Roots R)
def Single (I : Type) (m : Nat) :=
  ∀ (A : Ctx I R) (x : Nat → W I R), Input A m x →
    Build A (work m).single (fun B => RealOpen B (2^m) (spec T m x))
def Paired (I : Type) (m : Nat) :=
  ∀ (A : Ctx I R) (x y : Nat → W I R), Input A m x → Input A m y → ∀ f,
    Build A (work m).paired (fun B =>
      PairOpen B (2^m) (extra m) f (mode m) (spec T m x) (spec T m y))

def branches (m : Nat) (x : Nat → W I R) (f : Bool) (B : Ctx I R) :=
  RealOpen B (2*2^m) (Child T m x) ∧
  PairOpen B (2^m) (extra m) f (mode m) (spec T m (FmaFFT.Circuit.left x))
    (spec T m (FmaFFT.Circuit.right x (2^(m+2))))

theorem fork (a : Single T I (m+1)) (b : Paired T I m)
    (x : Nat → W I R) (u : Input A (m+2) x) (f : Bool) :
    Build A ((work (m+1)).single+(work m).paired) (branches T m x f) := by
  have size : 2^(m+2) = 4*2^m := by simp only [Nat.pow_succ]; omega
  have half : 2^(m+1) = 2*2^m := by rw [Nat.pow_succ,Nat.mul_comm]
  unfold Input at u
  have p := a A (ev x) (by intro j hj; apply u; omega)
  rw [half] at p
  have q := b A (FmaFFT.Circuit.left x) (FmaFFT.Circuit.right x (2^(m+2)))
    (by intro j hj; apply u; omega)
    (by intro j hj; apply u; split <;> omega) f
  exact p.both q

theorem inductionStep (a : Single T I (m+1)) (b : Paired T I m) :
    Single T I (m+2) ∧ Paired T I (m+2) := by
  have hr := Nat.two_pow_pos m
  have he := small m
  have size : 2^(m+2)=4*2^m := by simp only [Nat.pow_succ]; omega
  constructor
  · intro A x u
    rw [work,size]
    exact (fork T a b x u false).seq (n:=16*2^m-3-extra m)
      (fun _ _ v => mergeReal hr he T.hc (shape T m x) v.1 v.2)
  · intro A x y u v f
    rw [work,size,mode,show extra (m+2)=0 by simp [extra]]
    exact ((fork T a b x u false).both (fork T a b y v true)).seq (n:=80*2^m-12-2*extra m)
      (fun _ _ w => mergePair hr he T.hc (shape T m x) (shape T m y)
        w.1.1 w.2.1 w.1.2 w.2.2 f)

theorem allOpen (I : Type) (k : Nat) : Single T I k ∧ Paired T I k := by
  suffices (Single T I k ∧ Paired T I k) ∧ (Single T I (k+1) ∧ Paired T I (k+1)) from this.1
  induction k with
  | zero =>
    exact ⟨⟨fun _ x u => baseReal4 T x u,fun _ x y u v f => basePair4 T x y u v f⟩,
      ⟨fun _ x u => baseReal8 T x u,fun _ x y u v f => basePair8 T x y u v f⟩⟩
  | succ k ih => exact ⟨ih.2,inductionStep T ih.2.1 ih.1.2⟩

theorem allClosed (m : Nat) (x y : Nat → W I R)
    (hx : Input A (m+2) x) (hy : Input A (m+2) y) :
    Build A (complexCost (m+4)) (fun B => Complete B (2^(m+2)) (spec T (m+2) x) (spec T (m+2) y)) := by
  have a := (allOpen T I (m+1)).1
  have b := (allOpen T I m).2
  rw [← rootCost,show 2^(m+2)=4*2^m by simp only [Nat.pow_succ]; omega]
  exact ((fork T a b x hx false).both (fork T a b y hy false)).seq (n:=80*2^m-8-2*extra m)
    (fun _ _ w => mergeRoot (Nat.two_pow_pos _) (small m) T.hc (shape T m x) (shape T m y)
      w.1.1 w.2.1 w.1.2 w.2.2)

#print axioms allClosed
end ReflectFFT.Full

/-! ## Full natural-order complex outputs -/

namespace ReflectFFT.Full
open Lean.Grind FmaFFT FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {I R : Type} [CommRing R] [Scalars R] {A B C : Ctx I R}
variable {a b c d x y z w : W I R} {t s : R} {m n : Nat}

variable (T : Roots R)
omit [Scalars R] in
private theorem linear (x y : Nat → R) (z i : R) (n : Nat) :
    evalAt (fun l => x l + i*y l) z n = evalAt x z n + i*evalAt y z n := by
  induction n with
  | zero => simp only [evalAt]; grind
  | succ n ih => simp only [evalAt,ih]; grind

def Outputs (A : Ctx I R) (a b : Z I R) :=
  A (a.r ⊟ b.s) ∧ A (b.r ⊞ a.s)

theorem unpack {m : Nat} {x y : Nat → W I R}
    (h : Complete A (2^m) (spec T m x) (spec T m y))
    (k : Nat) (hk : k < 4*2^m) :
    Outputs A (spec T m x k) (spec T m y k) := by
  have endpoint (u v : Z I R) (a : A u.r) (b : A v.r)
      (c : u.s = fun _ => 0) (d : v.s = fun _ => 0) : Outputs A u v := by
    unfold Outputs
    rw [d,c,show u.r ⊟ (fun _ => 0) = u.r by wire_eq,show v.r ⊞ (fun _ => 0) = v.r by wire_eq]
    exact ⟨a,b⟩
  by_cases a : k = 0
  · subst k
    exact endpoint _ _ h.1.1 h.1.2.1 (zeroS T m x).1 (zeroS T m y).1
  by_cases b : k = 2*2^m
  · subst k
    exact endpoint _ _ h.1.2.2.1 h.1.2.2.2.1 (zeroS T m x).2 (zeroS T m y).2
  have half (l : Nat) (p : 0 < l) (q : l < 2*2^m) : Cross A (spec T m x l) (spec T m y l) := by
    by_cases e : l = 2^m
    · subst l; exact h.1.2.2.2.2
    exact h.2 l p q e
  have full : Cross A (spec T m x k) (spec T m y k) := by
    by_cases u : k < 2*2^m
    · exact half k (by omega) u
    have g := (half (4*2^m-k) (by omega) (by omega)).bar
    rw [←bar T m x _ (by omega),←bar T m y _ (by omega),Nat.sub_sub_self (by omega)] at g
    exact g
  exact ⟨full.1,full.2.1⟩

theorem complexBins {m : Nat} {x y : Nat → W I R}
    (h : Complete A (2^m) (spec T m x) (spec T m y))
    (k : Nat) (hk : k < 4*2^m) :
    Have A T.i (FT (4*2^m) (fun j => x j ⊞ T.i ⋆ y j) (T.w m) k) := by
  have u := unpack T h k hk
  refine ⟨_,_,u.1,u.2,?_⟩
  intro j
  have hx := congrFun (pos T m x k) j
  have hy := congrFun (pos T m y k) j
  simp only [FT,bin,Z.val,plus,sub,scale] at hx hy ⊢
  rw [linear,←hx,←hy]
  have := T.ii
  grind

-- Every operation receives only earlier wires. All wires remain scalar
-- on scalar inputs, including the two requested output coordinates.
theorem scalarRun {n : Nat} {B : Ctx (Samples R) R}
    (r : Run (initial R n) m B) (v : Samples R)
    (h : ∀ j, j < n → ok (v j).1 ∧ ok (v j).2) :
    ∀ u, B u → ok (u v) := by
  induction r with
  | nil =>
    rintro _ ⟨j,hj,rfl|rfl⟩
    · exact (h j hj).1
    · exact (h j hj).2
  | snoc _ x y p c hc ih =>
    rintro _ (u|rfl)
    · exact ih _ u
    · exact add (mul hc (ih _ y)) (mul (allowed p) (ih _ x))

theorem atCost (m : Nat) (hm : 3 ≤ m) :
    ∃ B, Run (initial R (2^m)) (complexCost m) B ∧
      ∀ k, k < 2^m → Have B T.i (FT (2^m) (signal T.i) (T.w (m-2)) k) := by
  by_cases h : m = 3
  · subst m
    have e := T.eighth 0
    simp only [Nat.pow_zero,Semiring.pow_one] at e
    change ∃ B, Run (initial R 8) (complexCost 3) B ∧
      ∀ k, k < 8 → Have B T.i (FT 8 (signal T.i) (T.w 1) k)
    rw [e]; exact complex8 T.i T.ii T.h T.hh T.hc
  obtain ⟨j,rfl⟩ : ∃ j, m = j+4 := ⟨m-4,by omega⟩
  have size : 2^(j+4) = 4*2^(j+2) := by rw [Nat.pow_succ,Nat.pow_succ _ (j+2)]; omega
  rw [size]
  let a := fun k (x : Samples R) => (x k).1
  let b := fun k (x : Samples R) => (x k).2
  obtain ⟨B,r,u⟩ := allClosed T j a b (A:=initial R (4*2^(j+2)))
    (fun k hk => ⟨k,hk,.inl rfl⟩) (fun k hk => ⟨k,hk,.inr rfl⟩)
  exact ⟨B,r,complexBins T (u (fun _ h => h))⟩

theorem reflectCircuit (m : Nat) (hm : 3 ≤ m) :
    ∃ (cost : Nat) (B : Ctx (Samples R) R),
      Run (initial R (2^m)) cost B ∧
      (∀ k, k < 2^m → Have B T.i (FT (2^m) (signal T.i) (T.w (m-2)) k)) ∧
      72 * (cost : Int) =
        (168 * (m : Int) - 145) * 2^m + 504 - 8 * (-1 : Int)^m := by
  obtain ⟨_,r,u⟩ := atCost T m hm
  exact ⟨_,_,r,u,sevenThirds m hm⟩

#print axioms scalarRun
#print axioms reflectCircuit
end ReflectFFT.Full
