"""Build, verify and replay a positive-exponent, unnormalized FFT."""

from dataclasses import dataclass, field
from hashlib import sha256
import io
import math

from program import numerical
from .count import short_count
from .emit import issue
from .graph import Graph, RealGraph
from .schedule import schedule
from .direct import direct
from .verify import validate


def _decode(slp):
    coeff = [1.0]
    ops = []
    outputs = []
    rows = io.StringIO(slp)
    next(rows)
    for line in rows:
        op, *args = line.split()
        values = list(map(int, args))
        if op == "C":
            coeff.append(numerical((values[0], tuple(zip(values[1::2], values[2::2])))))
        elif op == "D":
            i, j = values
            coeff.append(coeff[i] + coeff[j])
        elif op == "F":
            a, b, c = values
            ops.append((a, abs(b), coeff[c] if b > 0 else -coeff[c]))
        else:
            assert op == "Y"
            outputs.append(tuple(values))
    return tuple(ops), tuple(outputs)


@dataclass(frozen=True, slots=True)
class Plan:
    """A checked straight-line program. Each call allocates its own wire values."""

    n: int
    real: bool
    policy: str
    add: int
    fma: int
    depth: int
    slp: str = field(repr=False)
    proof: str = field(repr=False)
    _ops: tuple = field(repr=False)
    _outputs: tuple = field(repr=False)

    @property
    def ops(self):
        return self.add + self.fma

    @property
    def sha256(self):
        return sha256(self.slp.encode("ascii")).hexdigest()

    def write_cpp(self, out):
        """Write the verified program as one straight-line C++17 function."""

        def emit(line):
            out.write(line + "\n")

        prefix = "rfft" if self.real else "fft"
        scalar = "double" if self.real else "std::complex<double>"
        emit("#pragma once")
        emit("#include <cmath>")
        emit("#include <complex>")
        emit(f"// ABFMA 3 SHA-256 {self.sha256}")
        emit("namespace reflect_fft {")
        emit(
            f"inline void {prefix}_{self.n}_{self.policy}(const {scalar}* x, std::complex<double>* y) {{"
        )
        lanes = 1 if self.real else 2
        for j in range(self.n * lanes):
            part = "" if self.real else (".real()" if j % 2 == 0 else ".imag()")
            emit(f"    const double w{j + 1} = x[{j // lanes}]{part};")
        for i, (a, b, c) in enumerate(self._ops, self.n * lanes + 1):
            addend = f"w{a}" if a > 0 else f"-w{-a}"
            if abs(c) == 1.0:
                expr = f"{addend} {'+' if c > 0 else '-'} w{b}"
            else:
                expr = f"std::fma({c.hex()}, w{b}, {addend})"
            emit(f"    const double w{i} = {expr};")
        for j, (a, b) in enumerate(self._outputs):
            imag = f"w{b}" if b else "0.0"
            emit(f"    y[{j}] = std::complex<double>(w{a}, {imag});")
        emit("}")
        emit("} // namespace reflect_fft")

    def __call__(self, values):
        """Run binary64 FMA arithmetic. Real plans return bins 0 through n/2."""
        if not hasattr(math, "fma"):
            raise RuntimeError("evaluation requires Python 3.13 or newer with math.fma")
        if len(values) != self.n:
            raise ValueError(f"expected {self.n} input samples")
        if self.real:
            wires = [0.0] + [float(x) for x in values]
        else:
            wires = [0.0] + [float(t) for z in values for t in (z.real, z.imag)]
        for a, b, c in self._ops:
            wires.append(math.fma(c, wires[b], wires[a] if a > 0 else -wires[-a]))
        return [complex(wires[a], wires[b]) for a, b in self._outputs]


def plan(n, *, real=False, policy="short"):
    """Build a transform of power-of-two length, including its exact certificate.

    The short policy minimizes scalar operations in the frozen search.
    direct uses a closed orientation rule on the same graph.
    guard avoids small-angle cancellation. mixed and flops are complex only.
    """
    if not __debug__:
        raise RuntimeError("exact checks require assertions")
    if not isinstance(n, int) or n < 2 or n & (n - 1):
        raise ValueError("expected a power of two of at least 2")
    choices = ("short", "direct", "guard") + (() if real else ("mixed", "flops"))
    if policy not in choices:
        raise ValueError("choose a policy from " + ", ".join(choices))
    graph = (RealGraph if real else Graph)(n.bit_length() - 1)
    cert, a, b = issue(graph, direct(graph) if policy == "direct" else schedule(graph, policy))
    if policy in ("short", "direct"):
        assert a + b == 2 * len(graph.cells) - len(graph.links) - graph.extra
        assert a + b == short_count(n, real=real)
    del graph
    checked = validate(io.StringIO(cert))
    assert checked[0] == n and checked[5:8] == (a, b, a + b)
    start = cert.index("ABFMA 3 ")
    slp = "".join(line for line in io.StringIO(cert[start:]) if not line.startswith("P "))
    ops, outputs = _decode(slp)
    assert len(ops) == a + b and len(outputs) == (n // 2 + 1 if real else n)
    return Plan(n, real, policy, a, b, checked[-1], slp, cert, ops, outputs)
