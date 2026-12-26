prelude
import Submission.Q64Install

/- Uses the typed exact machine and Fourier semantics of the checked modules.
   Includes the work of order selection and the root query. -/
namespace Pro9.B10.LineWalsh
open OAI.PowerSaving OAI.PowerSaving.RAM Bench
open Ty AxisTensor ReelKit Modulus Spectral Q64
noncomputable section
set_option maxHeartbeats 1600000
variable [V:Venue] [Venue.Char0] [Quarter] [PhaseLaw] [Dual] [Reflect]

theorem allLengths :
 ∃ (W:Nat→Nat) (order:Prog false w w)
   (solve:Prog false (p w (p sc (a (c .left)))) (a (c .left))) (d:Nat),
   Refined W ∧ ∀ n,0<n →
    let bound:=(n+2)^d
    let o:=exec order n
    o.val = batchWorkModulus n ∧ W n+10*(n+2)≤bound ∧ o.peak≤bound ∧ o.valid ∧
    0<o.val ∧ o.val<8*n^3 ∧ o.val≤bound ∧
    ∀ x:Line,
     let r:=exec solve (n,knot o.val,Tape.tab n x)
     r.valid ∧ r.peak≤bound ∧ o.work+1+r.work≤W n ∧
     r.val=Tape.tab n (freq n (signedRoot false n) x) := by
 have engine:Runs walshBill := fun cl mode=>solver mode cl false
 obtain ⟨o,s,a,b,d,h⟩:=(kernel engine positive increasing).deliver (preparation increasing words)
 have r:=refined (f:=id) (fun n=>⟨Nat.le_refl _,by change n≤2*n;omega⟩) a b
 refine ⟨_,o,s,d,r,?_⟩
 intro n hn
 obtain ⟨v,x,y,z,lo,hi,t,hx⟩:=h n hn
 dsimp only
 refine ⟨v,x,y,z,?_⟩
 rw [v]
 exact ⟨lo,hi,t,hx⟩

#print axioms allLengths
end
end Pro9.B10.LineWalsh
