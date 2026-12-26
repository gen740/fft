"""Emit fixed x86-64 schedules of the archived 1,024-point circuit.

The partition labels are postorder stage IDs from native/partition.py.
Pack equal subtransforms first and adjacent frequencies further up the tree.
Never pad a lane with a repeated gate. No planner is used at runtime.
"""
from collections import Counter, defaultdict
from heapq import heappop, heappush
import gzip
import hashlib
import math
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from partition import partition, key
from diamond_cpu import sign_program

if not __debug__:
    raise SystemExit('enable assertions')

st, op, out, groups, live = partition(10)

# The algebraic constants live in results/1024.slp.gz. Pin their original
# binary64 evaluations as well, even when the host math library differs.
raw = gzip.decompress((HERE / 'gates.txt.gz').read_bytes())
assert hashlib.sha256(raw).hexdigest() == '1b848651de0afd493675f28606554c7293fd763b40cd5e97ff1ccaa58a06b6a2'
rows = raw.decode('ascii').splitlines()
assert list(map(int, rows.pop().split())) == sorted(out, key=out.get)
assert len(rows) == len(op) == 22240
for w, row in enumerate(rows, 2049):
    a, b, c = row.split()
    rounded = float.fromhex(c)
    x, y, local = op[w]
    assert (int(a), int(b)) == (x, y) and math.isclose(rounded, local, rel_tol=2e-14)
    assert (rounded == 1) == (local == 1)
    op[w] = x, y, rounded
sign, _ = sign_program(10, out, list(op.values()), None)


def packs():
    # Each entry contains (stage, frequency group) pairs in physical lane order.
    # The first two quartets cover residues -2,-1,0,1 and -4,-3,4,5.
    # Carry that order through the 64-point merge where shapes agree.
    result = []
    for roots in ((23,47,0,31), (11,42,7,38), (58,54), (16,)):
        for offset in range(4):
            for j in range(8 if offset == 3 else 1):
                result.append(tuple((s+offset,j) for s in roots))
    for roots in ((27,51,4,35), (20,)):
        for offset in (0,1):
            result.append(tuple((s+offset,0) for s in roots))

    # Isolate the special frequency at zero. At most two lanes are needed
    # for offsets 2,3. Larger frequencies come in adjacent groups of four.
    for s,n in enumerate(st):
        if n >= 128:
            for j in [0,1,2,*range(4,n//8,4)]:
                width = 1 if j < 2 else 2 if j == 2 else 4
                result.append(tuple((s,k) for k in range(j,j+width)))

    def combine(x,y):
        assert result.index(x) < result.index(y)
        result[result.index(x)] = x+y
        result.remove(y)

    # Complementary leaves share an instruction sequence but differ in
    # four sources. Assemble these operands by wire ID in value() below.
    for s in (17,20):
        combine(((s,0),), ((s+1,0),))
    combine(((59,0),(55,0)), ((60,0),(56,0)))
    for s in (19,61):
        seq = [a for a in result if a[0][0] == s]
        for j in (2,4,6):
            combine(seq[j], seq[j+1])
        if s == 19:
            combine(seq[4]+seq[5], seq[6]+seq[7])
    for a,b in ((22,29),(37,53),(46,62)):
        for j in (0,1,2):
            combine(next(q for q in result if q[0] == (a,j)),
                    next(q for q in result if q[0] == (b,j)))
    assert Counter(item for q in result for item in q) == Counter(groups.keys())
    return result


def group_info(group):
    info = [key(op,groups[pos],live) for pos in group]
    assert len({t[0] for t in info}) == 1 or group[0][0] in (17,20,59)
    assert len({len(groups[pos]) for pos in group}) == 1
    return list(zip(*(x[1] for x in info))), list(zip(*(groups[pos] for pos in group)))


all_groups = packs()
data = [group_info(p) for p in all_groups]
producer = {v:q for _,gs in data for q in gs if q[0] in live for v in q}


V={1:"double",2:"V2",4:"V4"}
D={1:"",2:"_mm",4:"_mm256"}


def load(buf,idx,r):
    return f'{buf}[{idx}]' if r==1 else f'{D[r]}_loadu_pd({buf}+{idx})'


def write(buf,idx,r,x):
    return f'{buf}[{idx}]={x};' if r==1 else f'{D[r]}_storeu_pd({buf}+{idx},{x});'


def vec(a):
    return a[0] if len(a)==1 else V[len(a)]+'{'+','.join(a)+'}'


def literal(a):
    return vec([v.hex() for v in a])


def expr(X,Y,q):
    r=len(q)
    left=[];right=[];coeff=[]
    for w in q:
        x,y,c=op[w]
        left.append(sign[w]*sign[abs(x)]*(1 if x>0 else -1))
        right.append(sign[w]*sign[abs(y)]*(1 if y>0 else -1))
        coeff.append(c)
    def neg(v,sg):
        if min(sg)==1:return v
        if r==1:return '-'+v
        return f'{D[r]}_xor_pd({v},{literal([0. if t>0 else -0. for t in sg])})'
    assert len({c==1 for c in coeff})==1
    if all(c==1 for c in coeff):
        if max(left)<0 and min(right)>0:return f'{Y}-{X}'
        a=neg(X,left)
        return f'{a}-{Y}' if max(right)<0 else f'{a}+{neg(Y,right)}'
    if r==1:
        return 'std::fma('+Y+','+literal([coeff[0]*right[0]])+','+neg(X,left)+')'
    minus=right[0]<0
    a=[v*t*right[0] for v,t in zip(coeff,right)]
    code=literal(a)
    if max(left)<0:
        kind='fnmsub' if minus else 'fmsub'
    else:
        X=neg(X,left)
        kind='fnmadd' if minus else 'fmadd'
    return f'{D[r]}_{kind}_pd({Y},{code},{X})'


def parts():
    chunks=[]
    for i,group in enumerate(all_groups):
        s,j = group[0]
        if st[s]<=32 or j%8==0:
            chunks.append([])
        chunks[-1].append(i)
    return chunks


def packed_lines(lines):
    """Fold interleaving into the first loads and last stores."""
    stores={}
    for line in lines:
        m=re.fullmatch(r'y\[(\d+)\]=(v\d+);',line)
        if m:
            stores[int(m[1])]=m[2],1
            continue
        m=re.fullmatch(r'_mm(256)?_storeu_pd\(y\+(\d+),(v\d+)\);',line)
        if m:stores[int(m[2])]=m[3],4 if m[1] else 2
    def ix(n):return 2*(n%1024)+n//1024
    def vread(m):
        r=4 if m[1] else 2
        k=int(m[2])
        return vec([f'x[{ix(k+j)}]' for j in range(r)])
    for line in lines:
        if '(y+' in line or line.startswith('y['):
            m=re.search(r'y(?:\+|\[)(\d+)',line)
            j=int(m[1])
            if j<1024:continue
            b,r=stores[j]
            a,u=stores[j-1024]
            assert r==u
            d=ix(j-1024)
            if r==1:
                yield write('y',d,2,vec([a,b]))
            else:
                p=f'l{j}';q=f'h{j}'
                yield f'const auto {p}={D[r]}_unpacklo_pd({a},{b});'
                yield f'const auto {q}={D[r]}_unpackhi_pd({a},{b});'
                if r==4:
                    yield write('y',d,4,f'_mm256_permute2f128_pd({p},{q},0x20)')
                    yield write('y',d+4,4,f'_mm256_permute2f128_pd({p},{q},0x31)')
                else:
                    yield write('y',d,4,f'join({p},{q})')
        elif 'x[' in line or '(x+' in line:
            line=re.sub(r'x\[(\d+)\]',lambda m:f'x[{ix(int(m[1]))}]',line)
            yield re.sub(r'_mm(256)?_loadu_pd\(x\+(\d+)\)',vread,line)
        else:yield line

def schedule(rows):
    where={w:i for i,q in enumerate(rows) for w in q}
    needs=[{abs(v) for w in q for v in op[w][:2]} for q in rows]
    deps=[{where[x] for x in vs if x in where} for vs in needs]
    # Visit ready packs using operands seen recently. Prefer a final use
    # and break ties deterministically by the original gate position.
    uses=Counter(v for vs in needs for v in vs)
    remaining=set(range(len(rows)));active=set()
    order=[]
    while remaining:
        def score(i):
            vs=needs[i]
            priority=sum(3*(v in active)+int(uses[v]==1) for v in vs)
            return priority,-i
        i=max((i for i in remaining if deps[i].isdisjoint(remaining)),key=score)
        order.append(i)
        remaining.remove(i)
        active.update(rows[i]);active.update(needs[i]);uses.subtract(needs[i])
    assert len(set(order))==len(rows)
    return [rows[i] for i in order]


def lower(packed):
    chunks=parts()
    order={w:t for t,chunk in enumerate(chunks) for i in chunk for ws in data[i][1] for w in ws}
    ins=[];nextuse=defaultdict(list)
    for t,chunk in enumerate(chunks):
        read={}
        for i in chunk:
            for vs in data[i][0]:
                if vs[0]>2048:
                    assert all(order[v]<t for v in vs)
                    for v in vs:nextuse[producer[v]].append(t)
                read[vs]=1
        ins.append(read)
    # Reserve scratch by vector width. A slot is reusable only after the
    # last consumer of every lane in the producing pack has returned.
    ends=defaultdict(list)
    pos={}
    free={1:[],2:[],4:[]}
    idx=0;blocks=[]
    def offset(v):
        return ((v-1)//2+(v%2==0)*1024) if v<=2048 else pos[v]
    def var(q):return 'v'+str(q[0])
    def fetch(vs):
        buf='x' if vs[0]<=2048 else 's'
        a=[offset(v) for v in vs]
        if a==list(range(a[0],a[0]+len(a))):return load(buf,a[0],len(vs))
        if len(vs)==4 and a[0]+1==a[1] and a[2]+1==a[3]:
            return f'join({load(buf,a[0],2)},{load(buf,a[2],2)})'
        return vec([load(buf,z,1) for z in a])
    def store(q,x):
        nonlocal idx
        r=len(q)
        if free[r]:
            off=heappop(free[r])
        else:
            idx=(idx+r-1)//r*r;off=idx;idx+=r
        for j,w in enumerate(q):
            assert w not in pos
            pos[w]=off+j
        ends[max(max(nextuse[producer[w]]) for w in q)].append((r,off))
        lines.append(write('s',off,r,x))
    for t,chunk in enumerate(chunks):
        lines=[]
        names={}
        def value(q):
            if q in names:return names[q]
            if q not in ins[t]:
                assert len(q) in (2,4)
                xs=[]
                for j,w in enumerate(q):
                    prev=next(z for z in names if len(z)==len(q) and z[j]==w)
                    xs.append(f'{names[prev]}[{j}]')
                return vec(xs)
            names[q]='a'+str(q[0])
            lines.append('const auto '+names[q]+'='+fetch(q)+';')
            return names[q]
        for i in chunk:
            rows = data[i][1]
            if not packed and len(rows)>=100:
                rows = schedule(rows)
            for q in rows:
                r=len(q)
                xx,yy=zip(*(tuple(map(abs,op[w][:2])) for w in q))
                X=value(xx)
                Y=value(yy)
                val=expr(X,Y,q)
                names[q]=var(q)
                lines.append('const auto '+var(q)+'='+val+';')
                if q[0] in out:
                    assert all(sign[w]==1 and out[w]==out[q[0]]+j for j,w in enumerate(q))
                    lines.append(write('y',out[q[0]],r,var(q)))
                elif q in nextuse:
                    store(q,var(q))
        for r,off in ends[t]:heappush(free[r],off)
        blocks.append(list(packed_lines(lines)) if packed else lines)
    return blocks,idx


def emit():
    blocks,n = lower(False)
    packed,m = lower(True)
    assert len(blocks)==len(packed)==60 and n==m==3208
    idx=n
    print("// Generated from the verified 1024-point program by generate.py.")
    print("// Each call computes a single positive-exponent DFT. Buffers are disjoint.")
    print("// packed=false selects two planes of 1024 doubles, true selects re,im pairs.")
    print('#pragma once\n#include <immintrin.h>\n#include <cmath>\nnamespace abfft { struct ExactAVX1024 {\n using V2=__m128d; using V4=__m256d;')
    print('static inline V4 join(V2 a,V2 b){return _mm256_insertf128_pd(_mm256_castpd128_pd256(a),b,1);}')
    print('static inline V2 getlo(V4 a){return _mm256_castpd256_pd128(a);}')
    print('static inline V2 gethi(V4 a){return _mm256_extractf128_pd(a,1);}')
    packed={i:p for i,p in enumerate(packed) if p!=blocks[i]}
    def emit_block(name,lines):
        print(f'static __attribute__((noinline)) void {name}(const double* __restrict x,double* __restrict y,double* __restrict s) {{')
        for line in lines:print('  '+line)
        print('}')
    for i,lines in enumerate(blocks):emit_block(f'b{i}',lines)
    for i,lines in packed.items():emit_block(f'p{i}',lines)
    for job in ('core','interleaved'):
        print(f'static __attribute__((noinline)) void {job}(const double* __restrict x,double* __restrict y) {{alignas(64) double s[{idx}];')
        for i in range(len(blocks)):
            tag='p' if job=='interleaved' and i in packed else 'b'
            print(f'{tag}{i}(x,y,s);')
        print('}')
    print("""static void transform(const double* __restrict x,double* __restrict y,bool packed){
 if(packed) interleaved(x,y); else core(x,y);
}
}; }""")



if __name__ == '__main__':
    emit()
