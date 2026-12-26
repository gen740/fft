"""Fixed recurrence and six-bit orientation rule. No training dependency."""
from pathlib import Path
from bridge import Bridge, Generate, kind
from walsh.mirror import Mirror

ROOT = Path(__file__).resolve().parent

def orientation(n, d):
    def second(i):
        j = n.down[i]
        return j >= 0 and n.links[j].b == i
    a, b, u = (n.cells[i] for i in (d.a, d.b, d.u))
    bits = (d.a & 1, second(d.u), second(d.v),
            a.tag == "W", u.tag == "H", b.tag == "E")
    address = sum(int(bit) << i for i, bit in enumerate(bits))
    return int(address in (0, 1, 8, 11, 14, 32, 38))

def route(m):
    return {k for k in (4, 5) if k <= m}, set()
