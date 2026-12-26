"""Rebuild Scheduled1024 from the fixed gates and seven local permutations.

No timing or target hardware is needed. Verify the emitted header separately
with ../verify.py. The integer indices below refer to rows of SIMD gates
within a slice of the original leaf, before the local permutation.
"""
from collections import defaultdict
from heapq import heappop, heappush
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from generate import D, expr, group_info, load, op, out, packs, parts, sign, st, vec, write

# Identical dependency patterns use the same instruction order in both layouts.
# These fixed orders favor last uses of FMA inputs, allowing destination reuse.
ORDER = {
    45: (
        14, 15, 16, 18, 20, 19, 21, 17, 22, 24, 23, 25, 32, 33, 34, 1, 0, 3, 2, 5, 4,
        13, 40, 41, 43, 42, 44, 8, 9, 30, 26, 27, 7, 6, 12, 35, 36, 38, 37, 39, 10,
        11, 31, 28, 29),
    46: (
        0, 1, 3, 2, 4, 14, 38, 10, 11, 34, 35, 5, 6, 8, 7, 9, 15, 39, 12, 13, 36, 37,
        16, 17, 18, 19, 20, 21, 22, 23, 43, 44, 45, 24, 31, 32, 33, 25, 26, 28, 29,
        30, 27, 40, 41, 42),
    66: (
        0, 1, 2, 3, 46, 48, 49, 50, 47, 51, 52, 53, 4, 5, 7, 62, 64, 6, 8, 14, 16, 9,
        10, 12, 63, 65, 11, 13, 15, 17, 18, 19, 21, 58, 60, 20, 22, 28, 30, 23, 24,
        26, 59, 61, 25, 27, 29, 31, 32, 33, 35, 54, 56, 34, 36, 42, 44, 37, 38, 40,
        55, 57, 39, 41, 43, 45),
    96: (
        4, 5, 60, 62, 63, 65, 64, 66, 61, 67, 68, 70, 69, 71, 0, 1, 2, 3, 6, 7, 9, 8,
        10, 16, 17, 20, 21, 88, 89, 92, 93, 11, 12, 14, 13, 15, 18, 19, 22, 23, 90,
        91, 94, 95, 24, 25, 27, 26, 28, 34, 35, 38, 39, 80, 81, 84, 85, 29, 30, 32,
        31, 33, 36, 37, 40, 41, 82, 83, 86, 87, 42, 43, 45, 44, 46, 52, 53, 56, 57,
        72, 73, 76, 77, 47, 48, 50, 49, 51, 54, 55, 58, 59, 74, 75, 78, 79),
    98: (
        4, 5, 66, 67, 83, 84, 24, 26, 27, 29, 28, 30, 25, 31, 32, 34, 33, 35, 44, 0,
        1, 2, 3, 45, 46, 48, 49, 50, 47, 51, 52, 53, 54, 55, 56, 58, 59, 60, 57, 61,
        62, 63, 64, 69, 65, 68, 70, 71, 75, 73, 77, 80, 72, 76, 74, 78, 79, 81, 86,
        82, 85, 87, 88, 92, 90, 94, 97, 89, 93, 91, 95, 96, 6, 7, 9, 8, 10, 16, 17,
        20, 21, 36, 37, 40, 41, 11, 12, 14, 13, 15, 18, 19, 22, 23, 38, 39, 42, 43),
    112: (
        0, 2, 4, 1, 3, 14, 38, 11, 10, 46, 35, 34, 49, 5, 6, 8, 7, 9, 15, 39, 64, 65,
        66, 67, 104, 106, 68, 74, 76, 69, 71, 73, 75, 77, 70, 72, 105, 107, 13, 12,
        93, 97, 98, 99, 47, 37, 36, 92, 94, 95, 96, 48, 16, 17, 18, 19, 20, 21, 22,
        23, 24, 31, 32, 33, 43, 44, 45, 25, 26, 27, 28, 29, 30, 50, 51, 52, 53, 108,
        110, 54, 60, 62, 78, 79, 80, 81, 82, 88, 90, 100, 102, 40, 41, 42, 55, 56,
        58, 109, 111, 57, 59, 61, 63, 83, 84, 86, 101, 103, 85, 87, 89, 91),
    142: (
        0, 1, 3, 2, 4, 14, 38, 11, 10, 46, 47, 35, 34, 51, 5, 6, 8, 7, 9, 15, 39, 70,
        71, 72, 73, 74, 75, 77, 79, 76, 78, 80, 81, 82, 83, 84, 85, 86, 87, 126, 127,
        128, 129, 130, 131, 132, 133, 13, 12, 107, 48, 49, 37, 36, 50, 106, 108, 109,
        111, 110, 112, 113, 114, 116, 115, 117, 16, 17, 18, 19, 20, 21, 22, 23, 24,
        31, 32, 33, 43, 44, 45, 25, 26, 27, 28, 29, 30, 52, 53, 54, 55, 56, 88, 89,
        90, 91, 92, 62, 63, 66, 67, 98, 99, 102, 103, 118, 119, 122, 123, 134, 135,
        138, 139, 40, 41, 42, 57, 58, 60, 59, 61, 64, 65, 68, 69, 136, 137, 140, 141,
        93, 94, 96, 95, 97, 100, 101, 104, 105, 120, 121, 124, 125),
}
for size, order in ORDER.items():
    assert sorted(order) == list(range(size))


def blocks_for(packed):
    def lanes(q):
        s,j = q[0]
        # A single unpack of two [r,i,r,i] vectors yields lanes 0,2,1,3.
        # Keep the same order at the top to avoid crossing 128-bit halves.
        if packed and len(q)==4 and ((st[s]>=128 and j>=4) or
                                     s in (23,24,25,26,11,12,13,14,27,28)):
            return q[0],q[2],q[1],q[3]
        return q

    data = [group_info(lanes(q))[1] for q in packs()]
    original = [[data[i] for i in chunk] for chunk in parts()]
    blocks = []

    def leaf(rows):
        # Materialize values before competing subgraphs fill all registers.
        starts = [i for i in (0,45,81,179) if i<len(rows)] + [len(rows)]
        blocks.extend([[rows[i:j]] for i,j in zip(starts,starts[1:])])

    for b,units in enumerate(original):
        if b==8:
            # Two 32-point variants have different tails but compatible
            # prefixes. Only the first 225 rows run as one four-lane unit.
            a,c = units[0],original[16][0]
            assert (len(a),len(c))==(321,291)
            assert all(len(x)==len(y)==2 for x,y in zip(a,c))
            leaf([x+y for x,y in zip(a[:225],c[:225])])
            blocks.append([a[225:],c[225:]])
        elif b==16:
            continue
        elif len(units)==1 and len(units[0]) in (111,291,321):
            leaf(units[0])
        else:
            blocks.append(units)
    assert len(blocks)==90
    return [[[rows[j] for j in ORDER.get(len(rows),range(len(rows)))]
             for rows in block] for block in blocks]


def input_load(vs):
    k=[(v-1)//2*2 for v in vs]
    ix=(vs[0]-1)%2
    if len(vs)>1 and all((v-1)%2==ix for v in vs):
        r=len(vs)
        if r==2 or (k[0]+2==k[2] and k[1]+2==k[3]):
            a,b=load('x',k[0],r),load('x',k[1],r)
            return f'{D[r]}_unpack{"hi" if ix else "lo"}_pd({a},{b})'
    return vec([load('x',v-1,1) for v in vs])

def packed_lines(lines):
    """Fold interleaving into the first loads and last stores."""
    stores={};done=set()
    for line in lines:
        m=re.fullmatch(r'y\[(\d+)\]=(v\d+);',line)
        if m:
            stores[int(m[1])]=m[2],1
            continue
        m=re.fullmatch(r'_mm(256)?_storeu_pd\(y\+(\d+),(v\d+)\);',line)
        if m:stores[int(m[2])]=m[3],4 if m[1] else 2
    def ix(n):return 2*(n%1024)+n//1024
    for line in lines:
        if '(y+' in line or line.startswith('y['):
            m=re.search(r'y(?:\+|\[)(\d+)',line)
            j=int(m[1])
            j=j%1024+1024
            if j not in done:
                done.add(j)
                continue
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
                    yield write('y',d,4,p)
                    yield write('y',d+4,4,q)
                else:
                    yield write('y',d,4,f'join({p},{q})')
        else:yield line

def lower(packed):
    chunks=blocks_for(packed)
    producer={v:q for chunk in chunks for unit in chunk for q in unit for v in q}
    order={v:t for t,chunk in enumerate(chunks) for unit in chunk for q in unit for v in q}
    ins=[];nextuse=defaultdict(list)
    for t,chunk in enumerate(chunks):
        read={}
        for unit in chunk:
            for q in unit:
                for vs in zip(*(tuple(map(abs,op[w][:2])) for w in q)):
                    assert len({order.get(v,-1)==t for v in vs})==1
                    if vs[0]<=2048 or order[vs[0]]<t:
                        read[vs]=1
                        for v in vs:
                            if v>2048:nextuse[producer[v]].append(t)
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
        if packed and buf=='x':return input_load(vs)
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
            names[q]='a'+str(len(names))
            lines.append('const auto '+names[q]+'='+fetch(q)+';')
            return names[q]
        for rows in chunk:
            for q in rows:
                r=len(q)
                xx,yy=zip(*(tuple(map(abs,op[w][:2])) for w in q))
                X=value(xx)
                Y=value(yy)
                val=expr(X,Y,q)
                names[q]=var(q)
                lines.append('const auto '+var(q)+'='+val+';')
                if q[0] in out:
                    assert all(sign[w]==1 and out[w]==out[q[0]]+([0,2,1,3][j] if packed and r==4 else j) for j,w in enumerate(q))
                    lines.append(write('y',out[q[0]],r,var(q)))
                elif q in nextuse:
                    store(q,var(q))
        for r,off in ends[t]:heappush(free[r],off)
        blocks.append(list(packed_lines(lines)) if packed else lines)
    return blocks,idx


def emit():
    blocks,n = lower(False)
    packed,m = lower(True)
    assert len(blocks)==len(packed)==90 and n==m==3180
    idx=n
    print("// Generated from the verified 1024-point program by schedule.py.")
    print("// Each call computes a single positive-exponent DFT. Buffers are disjoint.")
    print("// packed=false selects two planes of 1024 doubles, true selects re,im pairs.")
    print('#pragma once\n#include <immintrin.h>\n#include <cmath>\nnamespace abfft { struct Scheduled1024 {\n using V2=__m128d; using V4=__m256d;')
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
