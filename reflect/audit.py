"""Emit Lean checks for actual graph inventories. Run with python3 -m reflect.audit."""
from .graph import Graph, RealGraph
from .schedule import schedule


class Pair(RealGraph):
    """Expose the internal two-copy interface without adding a complex root."""

    def branch(self, x, n):
        return super().branch(x, n // 2)


def inventory(graph):
    schedule(graph, "short")  # Includes every orientation constraint.
    return f"⟨{2 * len(graph.cells)}, {len(graph.links)}, {graph.extra}⟩"


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    print("import Reflect\nopen ReflectFFT")
    for k in range(13):  # 4 through 16384
        m = k + 2
        r = inventory(RealGraph(m))
        b = inventory(Pair(m + 1))
        t = inventory(Graph(m))
        print(f"theorem stock{k} : layer {k} = ⟨{r}, {b}, {t}⟩ := by")
        if k >= 2:
            print(f"  rw [layer, stock{k-1}, stock{k-2}]")
        print("  decide")


if __name__ == "__main__":
    main()
