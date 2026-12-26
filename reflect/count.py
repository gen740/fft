"""Compact count for the Reflect short schedule. No circuit construction."""

def short_count(n, *, real=False):
    if not isinstance(n, int) or n < 2 or n & (n - 1):
        raise ValueError("expected a power of two of at least 2")
    if n < 16:
        return ({2: 2, 4: 6, 8: 19} if real else {2: 4, 4: 16, 8: 47})[n]
    older, current = 124, 316
    for m in range(6, n.bit_length()):
        older, current = current, current + 2 * older + 14 * ((1 << (m - 2)) - 1)
    total = older if n == 16 else current
    return (total - n - 2) // 2 if real else total
