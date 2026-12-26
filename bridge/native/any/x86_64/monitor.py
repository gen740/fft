"""Read Linux counters from a separate CPU while the benchmark is running."""
import csv
import os
from pathlib import Path
import sys
import time

cpu = int(sys.argv[1])
siblings = {int(i) for i in Path(f'/sys/devices/system/cpu/cpu{cpu}/topology/thread_siblings_list').read_text().strip().split(',')}
assert len(siblings)==2
sibling = (siblings-{cpu}).pop()
def sample():
    readings = []
    for line in Path('/proc/stat').read_text().splitlines():
        k,*v = line.split()
        if k.startswith('cpu') and k!='cpu':
            a=list(map(int,v[:8]))
            readings.append((sum(a),sum(a)-a[3]-a[4]))
    return readings
def pct(interval):
    total,busy=map(sum,zip(*interval))
    return round(100*busy/total,3) if total else ''
out=csv.writer(sys.stdout,lineterminator='\n')
out.writerow(['unix_time','cpu','sibling','cpu_busy_pct','sibling_busy_pct','other_busy_pct','scaling_khz','load1','load5','load15'])
last=sample()
while True:
    time.sleep(1)
    cur=sample()
    diff=[(t-t0,b-b0) for (t,b),(t0,b0) in zip(cur,last)]
    freq=Path(f'/sys/devices/system/cpu/cpu{cpu}/cpufreq/scaling_cur_freq')
    out.writerow([round(time.time(),3),cpu,sibling,pct([diff[cpu]]),pct([diff[sibling]]),
                  pct([v for i,v in enumerate(diff) if i not in siblings]),
                  freq.read_text().strip() if freq.is_file() else '',*os.getloadavg()])
    sys.stdout.flush()
    last=cur
