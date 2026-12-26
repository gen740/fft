"""Change the number of panel levels in the fixed exact Walsh program.

Applied AFTER rate.work and rate.install. Pinned upstream hashes are
checked in rate.py. Only the fixed-depth terms are changed. Other appearances
of 4 or 5 (e.g. parity padding and powers in the decay analysis) stay intact.
"""


def constants(levels):
    assert 6<=levels<=16
    path = 6*levels     # 45^d <= 2^(6d)
    reach = 8*levels    # 45^d 3^d <= 2^(8d)
    gain = reach + 164
    effort = 40*levels + 10
    payment = effort+16
    pen = effort+18
    ceiling = 2*pen+gain+22
    return path,reach,gain,effort,payment,pen,ceiling


def replace(text,old,new):
    if old not in text:
        raise ValueError("missing source: "+old[:55])
    return text.replace(old,new)


def work(text,d):
    ceiling = constants(d)[-1]
    text = replace(text,"def marginal (u:Nat):=680+10*Y (Y u+1)",r"""def highY : Nat→Nat→Nat
 | 0,x=>x
 | i+1,x=>Y (highY i x)
def marginal (u:Nat):="""+f"{ceiling+2}+10*Y (highY {d-5} (Y u+1))")
    text = replace(text,"theorem marginal_mono ",r"""theorem highY_mono (i:Nat) {x y:Nat}(h:x≤y): highY i x≤highY i y:=by
 induction i with
 | zero=>exact h
 | succ i ih=>exact ymono ih
theorem highY_bound (i:Nat) {x:Nat}(h:0<x): 0<highY i x ∧ highY i x≤x:=by
 induction i with
 | zero=>exact ⟨h,Nat.le_refl _⟩
 | succ i ih=>
    have t:Y (highY i x)≤highY i x:=(Nat.log2_lt (ne_of_gt ih.1)).mpr Nat.lt_two_pow_self
    exact ⟨ypos _,t.via ih.2⟩
theorem marginal_mono """)
    return replace(text,"(ymono (Nat.succ_le_succ (ymono h)))",
                   f"(ymono (highY_mono {d-5} (Nat.succ_le_succ (ymono h))))")


def install(text,d):
    path,reach,gain,effort,payment,pen,ceiling = constants(d)
    more = d-5
    # Increase work reserves while keeping the original 40 bits per level.
    for old,new in [
        ("2^210",f"2^{effort}"), ("2^(210-40*i)",f"2^({effort}-40*i)"),
        ("2^226",f"2^{payment}"), ("2^228",f"2^{pen}"), ("(2:Nat)^228",f"(2:Nat)^{pen}"),
        ("^200",f"^{gain}"), ("^36",f"^{reach}"), ("2 36 (82*2)",f"2 {reach} (82*2)"),
        ("^28",f"^{path}"), ("^(28+z)",f"^({path}+z)"), ("^39",f"^{path+11}"),
        ("Y C≤678",f"Y C≤{ceiling}"), ("exponentiation.threshold 800","exponentiation.threshold 2048"),
        ("set_option maxHeartbeats 1450000",
         "set_option exponentiation.threshold 2048\nset_option maxHeartbeats 2300000"),
    ]:
        text = replace(text,old,new)
    # Accounting, actual number of panels, and the inductive 'stairs' program.
    for prefix in ("acres k ","i≤","i<","if i=","credit k ","path k ","pp k ","limit k ",
                   "show coeff ","j<","j+1<","(r ","(n:=","by decide:0<"):
        if prefix=="(r ":
            text = replace(text,"(r 5).2",f"(r {d}).2")
        elif prefix=="(n:=":
            text = replace(text,"(n:=5) (X:=fun",f"(n:={d}) (X:=fun")
        elif prefix=="by decide:0<":
            text = replace(text,"working (by decide:0<5)",f"working (by decide:0<{d})")
        else:
            text = replace(text,prefix+"5",prefix+str(d))
    for old,new in [
        ("have e:=h 5 (le_refl _)",f"have e:=h {d} (le_refl _)"),
        ("board k 4",f"board k {d-1}"), ("covers _ 4",f"covers _ {d-1}"),
        ("by decide:4<5",f"by decide:{d-1}<{d}"), ("height:j+n=4",f"height:j+n={d-1}"),
        ("have e:j=4:=by omega",f"have e:j={d-1}:=by omega"),
        ("4 0 (by decide) rfl on",f"{d-1} 0 (by decide) rfl on"),
    ]:
        text = replace(text,old,new)
    # Preserve the five-level base estimate and prove the inductive step.
    text = replace(text,"def last (k:Nat):=Y (Y (Y (Y k)))",
                   "def baseLast (k:Nat):=Y (Y (Y (Y k)))\n"
                   f"def last (k:Nat):=highY {more} (baseLast k)")
    text = replace(text,"theorem tailBound:chain k 5≤82+5*logK (last k)",
                   "theorem tailBound:chain k 5≤82+5*logK (baseLast k)")
    text = replace(text,"theorem spend (l:",r"""theorem deeper (i:Nat):
 chain k (5+i)≤82+5*logK (highY i (baseLast k)):=by
 induction i with
 | zero=>exact g.tailBound
 | succ i ih=>
   let z:=Y (Y k)
   let v:=highY i (baseLast k)
   have vz:0<v ∧ v≤z:=by
     have p:=highY_bound i (show 0<baseLast k from ypos _)
     exact ⟨p.1,p.2.via ((ySmall (ypos z)).via (ySmall (ypos _)))⟩
   have lo:128≤z:=g.fat
   have y:logK v+1≤v:=ySmall vz.1
   change chain k (5+i)≤82+5*logK v at ih
   have c:chain k (5+i)<span k:=lt_of_le_of_lt (by omega : chain k (5+i)≤12*z) g.increase
   have s:= (Local.rise (k:=k) (a:=chain k (5+i))).2
   rw [div_eq_of_lt c] at s
   change leap k (chain k (5+i))≤82+5*logK (Y v)
   -- Above we only have chain <= 82+5 log v. Use Y v, not v, in the
   -- final multiplicative bound to obtain log(Y v) on the right.
   have t':Y (chain k (5+i))≤7+Y (Y v):=y_mul (show chain k (5+i)≤2^7*Y v by
     change chain k (5+i)≤128*(logK v+1)
     omega)
   change Y (chain k (5+i))≤7+(logK (Y v)+1) at t'
   omega
theorem spend (l:""")
    text = replace(text,":0<2) g.tailBound",f":0<2) (g.deeper {more})")
    text = replace(text,"(log2_self_le (ne_of_gt (ypos _))) _)",
                   f"(log2_self_le (ne_of_gt (highY_bound {more} (show 0<baseLast k from ypos _)).1)) _)")
    # Update the level-dependent correction in the rate difference.
    text = replace(text,"C*z*Y (Y z)^10",f"C*z*highY {more} (Y (Y z))^10")
    text = replace(text,
        " have d:Y (Y z)≤2^Y (Y u+1):=(y_mul e).via (by rw [Nat.add_comm];exact le_of_lt lt_log2_self)",
        f""" have ez:Y (Y z)≤Y u+1:=(y_mul e).viaEq (Nat.add_comm ..)
 have d:highY {more} (Y (Y z))≤2^Y (highY {more} (Y u+1)):=
    (highY_mono _ ez).via (le_of_lt lt_log2_self)
 have cap:Y (highY {more} (Y u+1))≤Y (Y u+1):=ymono (highY_bound _ (Nat.succ_pos _)).2""")
    return text
