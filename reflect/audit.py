"""Emit kernel checks of actual costs and parity row multiplicities."""
from collections import Counter

from .graph import Graph, RealGraph
from .schedule import schedule, constraints
from .direct import direct, roles


class Pair(RealGraph):
    """Expose the internal two-copy interface without adding a complex root."""

    def branch(self, x, n):
        return super().branch(x, n // 2)


def inventory(graph):
    schedule(graph, "short")
    direct(graph)
    names = list(roles(graph))
    counts = Counter((rhs, tuple(names[j] for j in ids)) for rhs, ids in constraints(graph))
    return f"⟨{2 * len(graph.cells)}, {len(graph.links)}, {graph.extra}⟩", counts


def block(row, count):
    rhs, variables = row
    names = ", ".join(f".dc {v}" if isinstance(v, int) else "." + v for v in variables)
    return f"({count}, {rhs}, [{names}])"


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    print("import Orientation\nopen ReflectFFT ReflectFFT.Ports")
    real, pair = {}, {}
    for k in range(13):  # 4 through 16384
        m = k + 2
        r, real[m] = inventory(RealGraph(m))
        b, pair[m] = inventory(Pair(m + 1))
        t, root = inventory(Graph(m))
        print(f"theorem stock{k} : layer {k} = ⟨{r}, {b}, {t}⟩ := by")
        if k >= 2:
            print(f"  rw [layer, stock{k-1}, stock{k-2}]")
        print("  decide")
        child = real[m-1] + pair[m-2] if k >= 2 else Counter()
        for mode, observed in (("real", real[m]), ("pair", pair[m]), ("root", root)):
            # Subtract the *measured* child histograms. Preserve signs:
            # Counter.__sub__ alone would silently discard negative entries.
            diff = observed.copy()
            diff.subtract(child)
            if mode != "real":
                diff.subtract(child)
            assert all(v >= 0 for v in diff.values())
            data = ", ".join(block(row, count) for row, count in diff.items() if count)
            target = f"boundary {m}" if k >= 2 else f"system {k}"
            print(f"example : ({target} .{mode}).Perm [{data}] := by decide")


if __name__ == "__main__":
    main()
