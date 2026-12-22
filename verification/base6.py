"""Finite checks for the digit identities in reports/09-base6-polarization.md."""
from collections import Counter


def digits6(n):
    while n:
        n, digit = divmod(n, 6)
        yield digit


def rational_length(n):
    k = 0
    while n:
        n = (2 * n) // 3
        k += 1
    return k


def ordinary(y):
    return y // 2 if y % 2 == 0 else 3 * y + 1


def add_poly(target, coeffs, factor=1, shift=0):
    for j, coeff in enumerate(coeffs, shift):
        target[j] += factor * coeff


def verify_cycle(seq):
    assert all(ordinary(x) == y for x, y in zip(seq, seq[1:] + seq[:1]))
    p = {d: Counter() for d in range(1, 5)}
    b, a = Counter(), Counter()
    for x in seq:
        digits = list(digits6(x))
        for j, d in enumerate(digits):
            if d in p:
                p[d][j] += 1
        if x % 2 == 0:
            add_poly(b, [d % 2 for d in digits])
        else:
            add_poly(a, [d // 2 for d in digits])
    depth = max([*a, *b, *(j for coords in p.values() for j in coords)], default=0)
    k = sum(x % 2 for x in seq)
    for j in range(depth + 3):
        assert p[1][j - 1] - p[4][j - 1] == b[j - 1] - b[j]
        assert p[1][j] + p[2][j] - p[3][j] - p[4][j] == (k if j == 0 else 0) + a[j - 1] - a[j]
    assert sum(b.values()) == sum(j * (p[1][j]-p[4][j]) for j in range(depth+1))


def verify_segment(y, k):
    assert y % 2 == 1
    start = y
    Q = S = D2 = asymmetry = 0
    for _ in range(k):
        y = 3 * y + 1
        e = local_count = 0
        while y % 2 == 0:
            local_count += (y // 6) % 6 % 2
            if e:
                drop = rational_length(y) - rational_length(y // 2)
                assert drop in (1, 2)
                D2 += drop == 2
            y //= 2
            e += 1
        assert 2 * local_count == e - 2 + 3 * (e % 2)
        Q += local_count
        S += e
        asymmetry += e - 2 + (e % 2)
    delta = rational_length(y) - rational_length(start)
    assert delta == 2 * k - S - D2
    assert 2 * (Q - D2 - delta) == 3 * asymmetry


if __name__ == "__main__":
    assert list(digits6(98)) == [2, 4, 2]
    assert list(digits6(49)) == [1, 2, 1]
    assert list(digits6(148)) == [4, 0, 4]
    verify_cycle([1, 4, 2])
    cases = [(1, 7), (3, 4), (7, 8), (27, 38), (49, 10), (837799, 64), (2**51 - 1, 50)]
    for seed, k in cases:
        verify_segment(seed, k)
    print(f"Base-six ledger: one cycle, seven segments, {sum(k for _, k in cases)} odd runs.")
