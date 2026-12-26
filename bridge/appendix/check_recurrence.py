"""Reproduce the count recurrence for fixed odd factors using the emitted DAG."""
import experiment as e
import csv,sys
w=csv.writer(sys.stdout,lineterminator='\n')
w.writerow(['odd_factor','m','n','ops','recurrence_expected','rotation_fusions','child_fusions'])
for d in (1,3,5,15,125):
    prev=[]
    for m in range(0,9 if d<=15 else 5):
        n=d*(1<<m)
        e.setup(n)
        dag=e.DAG(n)
        x=[(e.W(2*j+1,e.ONE),e.W(2*j+2,e.ONE)) for j in range(n)]
        z=[v for row in dag.deep(x) for v in dag.normalize(e.materialize(row))]
        assert len(z)==2*n
        c=len(dag.ops)
        expect=prev[-1]+2*prev[-2]+7*n//2-3 if m>=3 else c
        assert c==expect,(d,m,c,expect)
        prev.append(c)
        w.writerow([d,m,n,c,expect,dag.counts['fusions'],dag.counts['child_fusions']])
