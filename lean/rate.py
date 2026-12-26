"""Recheck a strengthened cost bound on the 13 pure Lean modules of #398.

Origin: bigospeedrun/verifier commit 711db82178af98beddcb5a8b2be5a0ec9388b075
submission submissions/dft/halitziyakartal-halitziyav10-logception2.
SOURCE is the directory containing Submission/*.lean. The original is
never changed. DEST is created for the modified proof.
"""
from pathlib import Path
import argparse
import hashlib
import os
import subprocess
import textwrap

ORDER = ("EngineCost CostCalculus WorkModulus GroupPrefix JointRate "
         "WeightedAdjacencyClosed FivePrograms SparseWalsh Hinge BareRadial "
         "PencilData SpinPlan Q64Install").split()


def once(text,old,new):
    if text.count(old)!=1:
        raise ValueError("unexpected upstream text near "+old[:60])
    return text.replace(old,new)


def work(text):
    text = once(text,"def surge (","def oldSurge (")
    text = once(text,"def extra (",r"""def marginal (u:Nat):=680+10*Y (Y u+1)
def shortRate (u:Nat):=u*(u+1)/2+u*marginal u
def surge (u:Nat):=min (oldSurge u) (shortRate u)
def extra (""")
    text = once(text,"theorem surge_mono {x y:Nat}(h:x≤y):surge x≤surge y:=",
                "theorem oldSurge_mono {x y:Nat}(h:x≤y):oldSurge x≤oldSurge y:=")
    return once(text,"theorem extraL ",r"""theorem marginal_mono {x y:Nat}(h:x≤y):marginal x≤marginal y:=
 Nat.add_le_add (Nat.le_refl _) (mul_le_mul_left 10 (ymono (Nat.succ_le_succ (ymono h))))
theorem shortRate_mono {x y:Nat}(h:x≤y):shortRate x≤shortRate y:=
 Nat.add_le_add (Nat.div_le_div_right (mul_le_mul h (Nat.succ_le_succ h)))
   (mul_le_mul h (marginal_mono h))
theorem surge_mono {x y:Nat}(h:x≤y):surge x≤surge y:=
 Nat.le_min.mpr ⟨(Nat.min_le_left ..).via (oldSurge_mono h),
                  (Nat.min_le_right ..).via (shortRate_mono h)⟩
theorem shortStep (u:Nat):
 shortRate u + (u+1) + marginal (u+1) ≤ shortRate (u+1) := by
 have h:u*marginal u≤u*marginal (u+1):=mul_le_mul_left u (marginal_mono (Nat.le_succ u))
 have e:(u+1)*(u+1+1)=u*(u+1)+2*(u+1):=by
   rw [Nat.mul_succ,Nat.succ_mul]
   omega
 unfold shortRate
 rw [e, Nat.succ_mul u (marginal (u+1))]
 omega
theorem extraL """)


def install(text):
    # Retain the old asymptotic envelopes and all the existing algorithms.
    text = once(text,"   unfold surge\n","   apply (Nat.min_le_left ..).via\n   unfold oldSurge\n")
    text = once(text,"theorem ratioStep {C z v:Nat}","theorem ratioStep {C z v:Nat} (hc:Y C≤678)")
    start = text.index(" let r:=u-8+Y u",text.index("theorem ratioStep"))
    end = text.index("theorem discount",start)
    old = text[start:end].replace("surge (u-1)","oldSurge (u-1)")
    text = text[:start]+r""" have a0:9≤u:=a
 have ha:Y C+(u+2)+Y (Y u+1)*10+oldSurge (u-1)≤oldSurge u:=by
"""+textwrap.indent(old,"  ")+r""" have hb:=shortStep (u-1)
 rw [Nat.sub_add_cancel (show 1≤u by omega)] at hb
 unfold marginal at hb
 have s:=Nat.min_le_left (oldSurge (u-1)) (shortRate (u-1))
 have t:=Nat.min_le_right (oldSurge (u-1)) (shortRate (u-1))
 change _≤surge u
 unfold surge
 exact Nat.le_min.mpr ⟨by omega,by omega⟩
"""+text[end:]
    text = once(text,"theorem discount (C:Nat):","theorem discount (C:Nat)(hc:Y C≤678):")
    text = once(text,"(ratioStep (twoDrop e)","(ratioStep hc (twoDrop e)")
    text = once(text,"theorem coverAll {d:Nat}","set_option exponentiation.threshold 800 in\n"
                "set_option maxRecDepth 4096 in\ntheorem coverAll {d:Nat}")
    text = once(text,"*gainC*42^2*5)).and","*gainC*42^2*5) (ypow (by decide) (by decide))).and")
    text = once(text,"\n unfold surge\n calc","\n apply (Nat.add_le_add_left (Nat.min_le_left ..) _).via\n unfold oldSurge\n calc")
    # Reuse the same invoice setup/proof obligations as the published 'stops'.
    start = text.index(" obtain ",text.index("theorem stops {f:Nat"))
    end = text.index(" obtain ⟨N,y⟩",start)
    extra = r"""
def Refined (W:Nat→Nat):Prop:=
 ∃B T:Nat,∀n:Nat,T≤n→W n^2≤
    B*weight n*(n.log2.log2.log2+1)^2*2^shortRate (fourth n)
theorem refined {f:Nat→Nat}(l:∀n,n≤f n ∧ f n≤2*n)(a b:CostWitness):
 Refined ((method price).total a b f):=by
"""+text[start:end]+r""" refine ⟨B,T,fun n hn=>(x n hn).via ?_⟩
 have e:extra n.log2.log2≤2^shortRate (fourth n):=by
   apply pow_le_pow_right (by decide)
   apply (Nat.min_le_right ..).via
   apply (Nat.min_le_right ..).via
   exact shortRate_mono (descend n.log2.log2.log2)
 apply le_trans _ (mul_le_mul_left (B*weight n*(n.log2.log2.log2+1)^2) e)
 unfold weight ratio
 exact le_of_eq (by ac_rfl)
#print axioms refined
#print axioms Pro9.B10.Q64.solver
"""
    pos = text.index("\nend\n",end)
    return text[:pos]+"\n"+extra+text[pos:]


ROOT = Path(__file__).resolve().parent
AUDIT = {
    "Submission/Q64Install": ("Pro9.B10.LineWalsh.refined", "Pro9.B10.Q64.solver"),
    "AllLengths": ("Pro9.B10.LineWalsh.allLengths",),
}


def prepare(source, target, depth):
    hashes = dict(line.split()[::-1] for line in (ROOT / "upstream.sha256").read_text().splitlines())
    modules = {}
    for name in ORDER:
        file = name + ".lean"
        data = (source / "Submission" / file).read_bytes()
        if hashlib.sha256(data).hexdigest() != hashes[file]:
            raise SystemExit("wrong source " + file)
        modules[name] = data.decode("utf-8")

    for name, transform in (("WorkModulus", work), ("Q64Install", install)):
        modules[name] = transform(modules[name])
        if depth > 5:
            import levels
            modules[name] = getattr(levels, transform.__name__)(modules[name], depth)

    target.mkdir(parents=True, exist_ok=False)
    folder = target / "Submission"
    folder.mkdir()
    for name, content in modules.items():
        (folder / (name + ".lean")).write_bytes(content.encode("utf-8"))
    (target / "AllLengths.lean").write_bytes((ROOT / "AllLengths.lean").read_bytes())


def check(target, lean):
    # Keep a relative --lean path valid after changing to the build directory.
    if os.path.dirname(lean):
        lean = os.path.abspath(lean)
    # Elan runs in the build directory, outside the repository.
    toolchain = (ROOT / "lean-toolchain").read_text().strip()
    env = dict(os.environ, LEAN_PATH=str(target), ELAN_TOOLCHAIN=toolchain)
    version = subprocess.check_output([lean, "--version"], env=env, text=True)
    print(version.strip(), flush=True)
    if not version.startswith("Lean (version " + toolchain.split(":v")[-1] + ","):
        raise SystemExit("expected " + toolchain)
    for module in ["Submission/" + name for name in ORDER] + ["AllLengths"]:
        print("checking", module, flush=True)
        result = subprocess.run(
            [lean, "-j1", "-DmaxHeartbeats=2000000", "-o", module + ".olean", module + ".lean"],
            cwd=target, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
        if result.returncode or "sorry" in result.stdout:
            print(result.stdout)
            raise SystemExit("Lean failed or found a placeholder in " + module)
        for theorem in AUDIT.get(module, ()):
            expected = f"'{theorem}' depends on axioms: [propext, Classical.choice, Quot.sound]"
            if expected not in result.stdout.splitlines():
                print(result.stdout)
                raise SystemExit("missing or unexpected axiom report for " + theorem)
            print(expected, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("dest", type=Path, help="new build directory")
    parser.add_argument("--lean", default="lean")
    parser.add_argument("--levels", type=int, choices=(5, 8, 16), default=5)
    parser.add_argument("--prepare-only", action="store_true")
    args = parser.parse_args()
    target = args.dest.resolve()
    prepare(args.source, target, args.levels)
    if not args.prepare_only:
        check(target, args.lean)


if __name__ == "__main__":
    main()
