"""Exercise arbitrary partial orientations and corrupt both proof sections."""
from io import StringIO
from random import Random
from diamond_emit import Network,Emit,count
from verify_diamond import check


def corrupt(text):
    rows=text.splitlines()
    boundary=rows.index("END")
    trials=0
    extra=("D","scale") if rows[0]=="ABDIAMOND 2" else ()
    for a,b,labels in ((0,boundary,("C","F","T","W","Y")),
                       (boundary+1,len(rows),("C","F","P","Y")+extra)):
        for tag in labels:
            bad=rows.copy()
            if tag=="scale":
                k=next(j for j in range(a,b) if rows[j].startswith("P ")
                       and any(int(x) for x in rows[j].split()[3::3]))
            else:k=next(j for j in range(a,b) if rows[j].startswith(tag+" "))
            v=bad[k].split()
            if tag=="C":v[1]=str(int(v[1])+1)
            elif tag=="P":v[1]=str(int(v[1])+2)
            elif tag=="D":v[1]=v[2]
            elif tag=="scale":v[3::3]=["0"]*len(v[3::3])
            else:v[1]=str(-int(v[1]))
            bad[k]=" ".join(v)
            try:check(iter(bad))
            except (AssertionError,KeyError,ValueError,StopIteration):
                trials+=1
            else:raise AssertionError(tag)
    return trials


def test(rot):
    rng=Random(287)
    tries=0
    for m in range(3,9):
        n=Network(m,True,rot)
        for i in range(10):
            q=None if i==0 else [rng.getrandbits(1) for d in n.links]
            buf=StringIO()
            p=Emit(n,q,buf,True)
            p.build()
            row=check(iter(buf.getvalue().splitlines()))
            assert row[-2]==count(m,rot)+p.live.count(0)
            tries+=1
    print("rot",rot,"proofs",tries,"corrupted_rejected",corrupt(buf.getvalue()))


if __name__=="__main__":
    if not __debug__:raise SystemExit("assertions required")
    test(False)
    test(True)
