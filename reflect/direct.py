"""Closed orientation rule for the Reflect short graph, with no search or repair."""
from .schedule import constraints, kind


def roles(g):
    """Use one tag per link, so every use of a bit has the same assignment."""
    for j, link in enumerate(g.links):
        k = kind(g, link)
        nxt = g.down[link.u]
        if k == "UUJJ" and nxt >= 0 and kind(g, g.links[nxt]) == "JJUU":
            if g.links[nxt].a == link.u:
                yield "even"
            else:
                yield g.dc_level[link.u]
        elif k in ("WWRR", "JJRR"):
            yield "left" if g.cells[link.u].x > 0 else "right"
        elif k == "WWHH" and j == 0:  # Complex eight-point base only.
            yield "base"
        else:
            yield "zero"


def bit(role):
    if isinstance(role, int):
        return (role // 2) % 2
    return int(role in ("left", "even", "base"))


def direct(g):
    q = list(map(bit, roles(g)))
    for rhs, indices in constraints(g):
        if sum(q[j] for j in indices) % 2 != rhs:
            raise ValueError(f"orientation mismatch at {indices}")
    return q
